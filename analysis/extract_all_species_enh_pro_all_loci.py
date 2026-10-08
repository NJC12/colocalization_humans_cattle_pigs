"""Stream the existing O2 mammalian track at a complete hg38 interval union.

Standard library only. Extraction retains exact source decimals and writes BED4.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def extract(chromosome, targets, source_dir, output):
    started = time.monotonic()
    chrom = 'chr' + str(chromosome)
    output = Path(output); output.mkdir(exist_ok=True, parents=True)
    source = Path(source_dir)/f'{chrom}.bed.gz'
    final = output/f'{chrom}.bed.gz'; temporary = final.with_suffix('.partial')
    stats = output/f'{chrom}.counts'
    # The source has five columns; the fifth is phyloP (verified against the
    # previous exact-site extraction). Both files must be coordinate-sorted.
    awk = r'''
    FILENAME==ARGV[1] {if($1==chrom) {n++; a[n]=$2; b[n]=$3; requested+=$3-$2}; next}
    $1==chrom {
      if(NF!=5 || $2<last_end || $3<=$2) {bad=1; exit 2}
      last_end=$3
      if($5 !~ /^[-+]?[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$/) {bad=1; exit 3}
      while(i<=n && b[i]<=$2) i++
      for(j=i;j<=n && a[j]<$3;j++) {
        lo=($2>a[j]?$2:a[j]); hi=($3<b[j]?$3:b[j]);
        if(hi>lo) {print chrom,lo,hi,$5; scored+=hi-lo; records++}
      }
    }
    END {print requested+0, scored+0, records+0, bad+0 > counts}
    '''
    with temporary.open('wb') as f:
        unzip = subprocess.Popen(['gzip','-dc',str(source)],stdout=subprocess.PIPE)
        scan = subprocess.Popen(['awk','-v',f'chrom={chrom}','-v','i=1','-v','OFS=\t',
                                 '-v',f'counts={stats}',awk,str(targets),'-'],stdin=unzip.stdout,stdout=subprocess.PIPE)
        unzip.stdout.close()
        zipout = subprocess.Popen(['gzip','-1c'],stdin=scan.stdout,stdout=f)
        scan.stdout.close()
        codes = (zipout.wait(), scan.wait(), unzip.wait())
    assert codes == (0,0,0), f'Extraction subprocesses failed: {codes}'
    requested, scored, records, bad = map(int, stats.read_text().split())
    assert requested > 0 and 0 < scored <= requested and bad == 0
    temporary.replace(final)
    stat = source.stat()
    info = dict(chromosome=chromosome, source=str(source),source_bytes=stat.st_size,
        source_mtime=stat.st_mtime, targets_sha256=sha256(targets), target_bases=requested,
        scored_bases=scored, missing_bases=requested-scored, records=records,
        output_sha256=sha256(final), extractor_sha256=sha256(__file__),
        elapsed_seconds=time.monotonic()-started)
    (output/f'{chrom}.json').write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(info),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--chromosome',type=int,required=True)
    parser.add_argument('--targets',required=True)
    parser.add_argument('--source',required=True)
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    extract(args.chromosome,args.targets,args.source,args.output)
