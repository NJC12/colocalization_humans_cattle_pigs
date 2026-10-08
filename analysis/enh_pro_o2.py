"""O2 task operations that can ONLY reuse the existing SSH control socket."""
from pathlib import Path
import json
import os
import subprocess
import sys
import tarfile
import io
import shlex

root = Path(__file__).resolve().parents[1]
task = root / 'notebook/results/all_species_enh_pro_eqtls/o2'
bin_dir = task / 'reuse_only_bin'
bin_dir.mkdir(parents=True, exist_ok=True)
socket = Path.home() / '.ssh/sockets/njc12@o2.hms.harvard.edu-22'
shim = bin_dir / 'ssh'
shim.write_text('''#!/Users/noah/miniforge3/bin/python3
import os, sys
if '-M' in sys.argv or '-f' in sys.argv:
    sys.exit('Fresh SSH connection forbidden for this task; reuse the existing master only.')
os.execv('/usr/bin/ssh', ['/usr/bin/ssh',
    '-o', 'BatchMode=yes', '-o', 'PasswordAuthentication=no',
    '-o', 'KbdInteractiveAuthentication=no', '-o', 'ControlMaster=no',
    '-o', 'RequestTTY=no', '-o', 'LogLevel=ERROR',
    '-o', 'ControlPath=/Users/noah/.ssh/sockets/njc12@o2.hms.harvard.edu-22',
    '-o', 'ProxyCommand=false', *sys.argv[1:]])
''')
shim.chmod(0o755)
if not socket.exists():
    sys.exit('Existing O2 control socket is unavailable. No authentication attempted.')
env = dict(os.environ, PATH=str(bin_dir)+os.pathsep+os.environ['PATH'], O2_SSH_PROBE_SECS='10')
check = subprocess.run([str(shim), '-O', 'check', 'o2'], env=env,
                       capture_output=True, text=True, timeout=15)
if check.returncode:
    sys.exit('Existing master is unavailable. No authentication attempted. '+check.stderr)
print(check.stderr.strip(), flush=True)
mode, *args = sys.argv[1:]
if mode == 'session':
    os.execvpe('o2-ssh', ['o2-ssh', 'bash --noprofile --norc'], env)
elif mode == 'forward':
    cmd = [str(shim), '-O', 'forward', '-R', '127.0.0.1:0:127.0.0.1:8877', 'o2']
elif mode == 'cancel_forward':
    # For a dynamically allocated forward, cancel the original requested port 0.
    port = int(args[0])
    cmd = [str(shim), '-O', 'cancel', '-R', f'127.0.0.1:{port}:127.0.0.1:8877', 'o2']
elif mode == 'command':
    cmd = ['o2-ssh', *args]
elif mode == 'rsync':
    cmd = ['o2-rsync', *args]
elif mode == 'upload':
    destination, *files = args
    data = io.BytesIO()
    with tarfile.open(fileobj=data, mode='w') as archive:
        for filename in files:
            archive.add(filename, arcname=Path(filename).name)
    cmd = ['o2-ssh', 'tar -xf - -C ' + shlex.quote(destination)]
    print(json.dumps(cmd), flush=True)
    result = subprocess.run(cmd, env=env, input=data.getvalue(), timeout=180)
    sys.exit(result.returncode)
else:
    sys.exit('Use command or rsync')
print(json.dumps(cmd), flush=True)
result = subprocess.run(cmd, env=env, timeout=180)
sys.exit(result.returncode)
