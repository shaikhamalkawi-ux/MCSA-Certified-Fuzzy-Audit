"""Fetch the original Colas et al. raw recordings from the pinned source.
No data are bundled. Check the source terms before redistribution.
"""
import argparse,hashlib,json
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import quote
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);a=ap.parse_args()
    manifest=Path(__file__).with_name('source_manifest.json');m=json.loads(manifest.read_text())
    a.inputs.mkdir(parents=True,exist_ok=True);(a.inputs/'source_manifest.json').write_bytes(manifest.read_bytes())
    for rec in m['files']:
        p=a.inputs/rec['name'];url='https://raw.githubusercontent.com/npusteln/stickslip/'+m['commit']+'/'+quote(rec['path'])
        b=p.read_bytes() if p.exists() else urlopen(url,timeout=120).read()
        sha=hashlib.sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()
        if sha!=rec['sha'] or len(b)!=rec['size']:raise RuntimeError('source hash mismatch: '+rec['name'])
        p.write_bytes(b);print('VERIFIED',rec['name'],len(b),sha)
if __name__=='__main__':main()
