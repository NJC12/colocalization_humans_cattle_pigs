"""Loopback-only file transfer endpoint exposed through the existing O2 master."""
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from pathlib import Path
import hashlib
import json
import secrets

root = Path(__file__).resolve().parents[1]/'notebook/results/all_species_enh_pro_eqtls/o2'
token = secrets.token_hex(20)
(root/'transfer_endpoint.json').write_text(json.dumps({'path':'/'+token}))

class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(root), **kwargs)

    def do_POST(self):
        length = int(self.headers.get('Content-Length', '0'))
        if self.path != '/'+token or not 0 < length < 20_000_000:
            self.send_error(400)
            return
        data = self.rfile.read(length)
        if len(data) != length:
            self.send_error(400)
            return
        (root/'results.tar.gz').write_bytes(data)
        self.send_response(200)
        self.end_headers()
        self.wfile.write(hashlib.sha256(data).hexdigest().encode()+b'\n')
        print('Received results:', len(data), flush=True)

print('Transfer server listening on 127.0.0.1:8877', flush=True)
ThreadingHTTPServer(('127.0.0.1',8877),Handler).serve_forever()
