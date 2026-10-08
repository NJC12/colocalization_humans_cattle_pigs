"""Receive chromosome score files via a reverse forward on the existing master.

Loopback only; streaming transfer; bounded names/sizes; no credentials logged.
"""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import hashlib
import json
import re
import secrets

ROOT=Path(__file__).resolve().parents[1]/'notebook/results/all_species_enh_pro_all_loci/o2'
ROOT.mkdir(exist_ok=True,parents=True)
(ROOT/'parts').mkdir(exist_ok=True)
endpoint_file=ROOT/'transfer_endpoint.json'
if endpoint_file.exists():
    token=json.loads(endpoint_file.read_text())['path'][1:]
else:
    token=secrets.token_hex(24)
    endpoint_file.write_text(json.dumps({'path':'/'+token}))


class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args):
        pass

    def do_GET(self):
        if self.path!='/'+token+'/targets_hg38.bed':
            self.send_error(404);return
        path=ROOT.parent/'cache/targets_hg38.bed'
        self.send_response(200)
        self.send_header('Content-Length',str(path.stat().st_size))
        self.end_headers()
        with path.open('rb') as f:
            for chunk in iter(lambda:f.read(1024*1024),b''):
                self.wfile.write(chunk)
        print('Sent targets_hg38.bed',path.stat().st_size,'bytes',flush=True)

    def do_POST(self):
        prefix='/'+token+'/'
        name=self.path[len(prefix):] if self.path.startswith(prefix) else ''
        size=int(self.headers.get('Content-Length','0'))
        is_chromosome=bool(re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2])\.(?:bed\.gz|json)',name))
        is_record=name in {'job_accounting.tsv','job_logs.tar.gz'}
        if not (is_chromosome or is_record) or not 0<size<500_000_000:
            self.send_error(400); return
        path=(ROOT/'parts' if is_chromosome else ROOT)/name
        temporary=path.with_suffix(path.suffix+'.partial')
        remaining=size; digest=hashlib.sha256()
        with temporary.open('wb') as f:
            while remaining:
                chunk=self.rfile.read(min(1024*1024,remaining))
                if not chunk:
                    self.send_error(400); return
                f.write(chunk); digest.update(chunk); remaining-=len(chunk)
        temporary.replace(path)
        self.send_response(200); self.end_headers()
        self.wfile.write((digest.hexdigest()+'\n').encode())
        print('Received',name,size,'bytes',flush=True)


print('Transfer endpoint listening on 127.0.0.1:8877',flush=True)
ThreadingHTTPServer(('127.0.0.1',8877),Handler).serve_forever()
