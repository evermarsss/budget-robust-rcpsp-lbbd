'''Download the three unmodified upstream BG source files for local use.'''
from pathlib import Path
import hashlib
from urllib.request import urlopen
url='https://raw.githubusercontent.com/boldm1/two-stage-robust-RCPSP/94e7bc23e0ee82574335f11850a554766a85f673/code/'
root=Path(__file__).resolve().parent / 'bold2021_author_source/two-stage-robust-RCPSP-master/code'
root.mkdir(parents=True,exist_ok=True)
for name,digest in {'load_instance.py': 'c14b6dcb12809163819c94cb697e51d01b975c4e2e42903dbdafb547498ff96f', 'warm_start.py': 'd20e700178272493e764396eeb600a9112b6ff07f2fee3a829c2e2e8fecbd134', 'warmstart_model_trans.py': '027fa7cfbd4e0e3687952e5d4247400bca7da3d37f71c618d13798ef07e2faf7'}.items():
    file=root/name
    buf=file.read_bytes() if file.exists() else urlopen(url+name,timeout=45).read()
    if hashlib.sha256(buf).hexdigest()!=digest:
        raise ValueError('Source hash mismatch: '+name)
    if not file.exists():
        file.write_bytes(buf)
    print('Verified',name)
