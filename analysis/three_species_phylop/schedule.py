"""Submit compute jobs for staged archives and the final PhyloP comparison."""

import argparse
import csv
import json
import math
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

from extract import AUTOSOMES
from map_sites import write_table


def slurm(*args):
    return subprocess.check_output(args, text=True).strip()


def accounting(jobs):
    return [line.split("|") for line in slurm(
        "sacct", "--noheader", "--parsable2", "-j", ",".join(jobs),
        "--format=JobID%50,State,ElapsedRaw,MaxRSS,TotalCPU,ExitCode",
    ).splitlines()]


def job_state(job):
    queued = slurm("squeue", "-h", "-u", os.environ["USER"], "-o", "%F").splitlines()
    if job in queued:
        return None
    rows = accounting([job])
    states = [state for identifier, state, *_ in rows if "." not in identifier and identifier != job]
    if not states:
        states = [state for identifier, state, *_ in rows if identifier == job]
    return all(state == "COMPLETED" for state in states) if states else None


def submit(root, label, command, *, memory, minutes, array=None):
    options = ["--array", array] if array else []
    log_name = "%x-%A_%a.out" if array else "%x-%j.out"
    job = slurm("sbatch", "--parsable", "--partition=short", "--cpus-per-task=1", f"--mem={memory}G",
                f"--time={minutes}", "--job-name", f"gtex-{label}", "--output", str(root / "logs" / log_name),
                *options, "--wrap", command).split(";")[0]
    print(f"{label}: {job} ({memory} GiB, {minutes} min)", flush=True)
    return job


def measure(root, pilot_jobs):
    print(f"Waiting for pilots {', '.join(pilot_jobs)}", flush=True)
    while True:
        states = [job_state(job) for job in pilot_jobs]
        if False in states:
            raise RuntimeError("A blood pilot failed. Inspect its Slurm log before running full extraction.")
        if all(states):
            break
        time.sleep(30)
    rows = accounting(pilot_jobs)
    write_table(root / "logs/pilot_accounting.tsv", ("JobID", "State", "ElapsedRaw", "MaxRSS", "TotalCPU", "ExitCode"), rows)
    for job in pilot_jobs:
        with (root / "logs/pilot_seff.txt").open("a") as report:
            subprocess.run(["seff", job], stdout=report, check=True)
    elapsed = [int(elapsed) for job, state, elapsed, *_ in rows if job in pilot_jobs and state == "COMPLETED"]
    # Bound time using the largest chromosome count, with extra margin for
    # tissue differences and the absence of full-file latency in a pilot.
    minutes = min(720, max(45, math.ceil(max(elapsed) * 29 * 4 / 60)))
    # Human and pig retain one map for the entire tissue, while cattle runs
    # each chromosome in a separate subprocess. Scale the first two pilots
    # conservatively for whole-genome occupancy.
    peak_gib = [0.0]
    for job, _, _, rss, *_ in rows:
        if job.split(".")[0] not in (pilot_jobs[0], pilot_jobs[2]) or not rss:
            continue
        match = re.fullmatch(r"([0-9.]+)([KMG])", rss)
        if match:
            amount, unit = match.groups()
            peak_gib.append(float(amount) / {"K": 1024**2, "M": 1024, "G": 1}[unit])
    memory = max(4, math.ceil(20 * max(peak_gib)))
    return minutes, memory


def schedule(root, pilot_jobs, profile_job=None):
    state_path = root / "logs/schedule.json"
    if state_path.exists():
        state = json.loads(state_path.read_text())
    else:
        minutes, memory = measure(root, pilot_jobs)
        state = {"minutes": minutes, "memory": memory, "phase": "extract", "job": None, "attempts": {}}

    def save():
        temporary = state_path.with_suffix(".json.partial")
        temporary.write_text(json.dumps(state, indent=2) + "\n")
        temporary.replace(state_path)

    def python(script):
        return shlex.join([sys.executable, str(root / "code" / script), str(root)])

    if profile_job and state.get("profile_job") != profile_job:
        while (success := job_state(profile_job)) is None:
            time.sleep(30)
        if not success:
            raise RuntimeError(f"Direct pilot measurements failed in job {profile_job}")
        profiles = [(species, *(root / "logs" / f"profile-{species}.tsv").read_text().strip().split("\t"))
                    for species in AUTOSOMES]
        write_table(root / "logs/direct_pilot_usage.tsv", ("species", "max_rss_KiB", "elapsed_seconds",
                    "user_cpu_seconds", "system_cpu_seconds"), profiles)
        peak_kib = max(int(row[1]) for row in profiles if row[0] in ("human", "pig"))
        state["memory"] = max(4, math.ceil(20 * peak_kib / 1024**2))
        state["profile_job"] = profile_job
        print(f"Direct pilot measurements finished. Tissue budget is {state['memory']} GiB.", flush=True)

    files = []
    for species in AUTOSOMES:
        with (root / "code" / f"{species}.tsv").open() as manifest:
            for index, (tissue, filename, *_) in enumerate(csv.reader(manifest, delimiter="\t")):
                files.append((species, index, root / "raw" / species / filename,
                              root / "derived/tissue" / species / tissue / "cutoff.tsv"))

    save()
    while state["phase"] != "done":
        if state["job"]:
            success = job_state(state["job"])
            if success is None:
                time.sleep(30)
                continue
            if state["phase"] != "extract":
                if not success:
                    raise RuntimeError(f"{state['phase']} job {state['job']} failed")
                state["phase"] = {"mapping": "score", "score": "summary", "summary": "done"}[state["phase"]]
            state["job"] = None
            save()
        if state["phase"] == "extract":
            remaining = [(species, index, raw) for species, index, raw, output in files if not output.exists()]
            if not remaining:
                state["phase"] = "mapping"
                state["job"] = submit(root, "mapping", python("map_sites.py"), memory=6, minutes=120)
            else:
                ready, failed = [], []
                for species, index, raw in remaining:
                    if not raw.exists():
                        continue
                    key = f"{species}:{index}"
                    if state["attempts"].get(key, 0) >= 2:
                        failed.append(key)
                    else:
                        ready.append((species, index))
                if not ready:
                    if failed:
                        raise RuntimeError(f"Tissue extraction reached its retry limit: {', '.join(failed)}")
                    time.sleep(60)
                    continue
                batch = root / "logs" / f"batch-{time.time_ns()}.tsv"
                batch.write_text("".join(f"{species}\t{index}\n" for species, index in ready))
                command = "bash -c " + shlex.quote(
                    f"set -e; IFS=$'\\t' read -r species index < <(sed -n \"${{SLURM_ARRAY_TASK_ID}}p\" {shlex.quote(str(batch))}); "
                    f'{python("extract.py")} "$species" --index "$index"'
                )
                state["job"] = submit(root, "tissue", command, memory=state.get("memory", 4),
                                      minutes=state["minutes"], array=f"1-{len(ready)}%4")
                for species, index in ready:
                    key = f"{species}:{index}"
                    state["attempts"][key] = state["attempts"].get(key, 0) + 1
        elif state["phase"] == "score":
            state["job"] = submit(root, "score", python("summarize.py") + ' --chromosome "$SLURM_ARRAY_TASK_ID"',
                                  memory=4, minutes=60, array="1-22%4")
        elif state["phase"] == "summary":
            image = "/n/app/containers/shared/lindsley/nf-core/scdownstream/dev.bak/community.wave.seqera.io-library-scanpy-1.10.4--c2d474f46255931c.img"
            plot = shlex.join(["singularity", "exec", "--cleanenv", "--bind", f"{root}:{root}",
                               "--env", f"MPLCONFIGDIR={root}/derived/results/.mplcache", image, "python",
                               str(root / "code/plot.py"), str(root)])
            state["job"] = submit(root, "summary", python("summarize.py") + " && " + plot, memory=2, minutes=20)
        save()
    print("PhyloP tables and figures complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--pilots", nargs=3, required=True, metavar=("HUMAN", "CATTLE", "PIG"))
    parser.add_argument("--profile-job", help="Slurm job ID for direct /usr/bin/time pilot measurements")
    args = parser.parse_args()
    os.chdir(args.root)
    schedule(args.root, args.pilots, args.profile_job)
