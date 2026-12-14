#!/usr/bin/env bash
# Run on an O2 transfer host, with one process per species or reference set.
set -euo pipefail
cd "${1:?Pass the scratch analysis directory}"
group=${2:?Pass a download manifest name}
shard=${3:-all}
case "$group" in
    human|cattle|pig) destination=raw/$group ;;
    chains) destination=chains ;;
    *) exit 2 ;;
esac
mkdir -p "$destination" logs
case "$shard" in
    all|odd|even) ;;
    *) exit 2 ;;
esac
lock="logs/stage-$group"
if [[ $shard != all ]]; then
    lock="$lock-$shard"
fi
exec 9>"$lock.lock"
flock -n 9

download() {
    local path=$1 url=$2 expected_bytes=$3 checksum=$4 partial=$1.partial
    local retry success=0 partial_bytes=0 rejected
    if [[ -s $path ]]; then
        return
    fi
    echo "$(date -Is) $path"
    if [[ -f $partial ]]; then
        partial_bytes=$(stat -c '%s' "$partial") || return 1
    fi
    for retry in 1 2 3 4; do
        if [[ -n $expected_bytes ]] && (( partial_bytes >= expected_bytes )); then
            break
        fi
        if curl --fail --location --silent --show-error \
            --connect-timeout 20 --speed-time 90 --speed-limit 1024 \
            --continue-at - --output "$partial" "$url"; then
            success=1
            break
        fi
        if [[ -f $partial ]]; then
            partial_bytes=$(stat -c '%s' "$partial") || return 1
        fi
        sleep 15
    done
    if [[ -n $expected_bytes ]]; then
        [[ -f $partial ]] || return 1
        partial_bytes=$(stat -c '%s' "$partial") || return 1
        (( partial_bytes >= expected_bytes )) || return 1
        if (( partial_bytes != expected_bytes )) ||
            ! printf '%s  %s\n' "$checksum" "$partial" | md5sum --check --status; then
            rejected="$partial.invalid.$(date +%s%N)"
            mv -- "$partial" "$rejected" || return 1
            echo "$(date -Is) size or checksum mismatch, saved $rejected" >&2
            return 1
        fi
    else
        [[ $success == 1 ]] || return 1
    fi
    [[ -s $partial && $(od -An -N2 -t x1 "$partial" | tr -d ' \n') == 1f8b ]] || return 1
    mv -- "$partial" "$path"
}

# Blood runs first so the compute pilot can start while later files transfer.
for attempt in 1 2 3; do
    failures=0
    while IFS=$'\t' read -r tissue filename url expected_bytes checksum; do
        if ! download "$destination/$filename" "$url" "$expected_bytes" "$checksum"; then
            echo "$(date -Is) failed to stage $filename (pass $attempt)" >&2
            failures=$((failures + 1))
        fi
    done < <(
        awk -F '\t' '$1=="Whole_Blood"; $1!="Whole_Blood" {later[++n]=$0} END {for (i=1;i<=n;i++) print later[i]}' "code/$group.tsv" |
            awk -v shard="$shard" 'shard=="all" || (shard=="odd" && NR%2==1) || (shard=="even" && NR%2==0)'
    )
    if [[ $failures == 0 ]]; then
        echo "$(date -Is) completed $group $shard"
        exit 0
    fi
    sleep 60
done
exit 1
