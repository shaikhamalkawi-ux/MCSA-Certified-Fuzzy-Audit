"""Fetch the six verified native source objects and check SHA-256 before preparation."""
from pathlib import Path
import argparse,csv,hashlib,urllib.request,tarfile
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('out',type=Path);n=a.parse_args();n.out.mkdir(exist_ok=True,parents=True)
    for row in csv.DictReader(open(Path(__file__).with_name('source_manifest.csv'))):
        p=n.out/row['file']
        if not p.exists() or sha(p)!=row['sha256']:
            tmp=p.with_suffix(p.suffix+'.part')
            urllib.request.urlretrieve(row['url'],tmp)
            if tmp.stat().st_size!=int(row['bytes']) or sha(tmp)!=row['sha256']:raise ValueError(f"source changed or incomplete: {tmp}")
            tmp.replace(p)
        print(row['file'],'SHA256 verified')
    root=n.out/'kit';root.mkdir(exist_ok=True)
    with tarfile.open(n.out/'kit.tar') as t:t.extractall(root,filter='data')
