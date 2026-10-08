"""Stream completed chromosome outputs to the local endpoint via existing SSH.

Run on the already-authenticated O2 login shell. Endpoint credentials are read
from an ephemeral file, never logged or embedded in scientific provenance.
"""
from pathlib import Path
import argparse
import hashlib
import http.client
import json

parser=argparse.ArgumentParser()
parser.add_argument('--root',required=True)
parser.add_argument('--port',required=True,type=int)
parser.add_argument('--chromosomes',default=','.join(map(str,range(1,23))))
args=parser.parse_args()
root=Path(args.root)
endpoint=json.loads((root/'transfer_endpoint.json').read_text())['path']
for chrom in map(int,args.chromosomes.split(',')):
    info=json.loads((root/'parts'/f'chr{chrom}.json').read_text())
    for suffix in ['bed.gz','json']:
        path=root/'parts'/f'chr{chrom}.{suffix}'
        connection=http.client.HTTPConnection('127.0.0.1',args.port,timeout=120)
        connection.putrequest('POST',endpoint+'/'+path.name)
        connection.putheader('Content-Length',str(path.stat().st_size))
        connection.endheaders()
        digest=hashlib.sha256()
        with path.open('rb') as f:
            for chunk in iter(lambda:f.read(1024*1024),b''):
                connection.send(chunk);digest.update(chunk)
        response=connection.getresponse();reply=response.read().decode().strip()
        assert response.status==200,(path.name,response.status)
        assert reply==digest.hexdigest(),path.name
        if suffix=='bed.gz':
            assert digest.hexdigest()==info['output_sha256'],path.name
        connection.close()
        print('Transferred and SHA256 verified:',path.name,path.stat().st_size,flush=True)
