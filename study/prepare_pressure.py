"""Prepare only the public UCI hydraulic aggregates for check_pressure.py."""
import csv,sys
from pathlib import Path
from urllib.request import urlretrieve
from download import sha
from prepare import hydraulic

def prepare(dest):
    dest.mkdir(parents=True,exist_ok=True)
    source=Path(__file__).resolve().parents[1]/'benchmark'/'source_manifest.csv'
    with source.open() as f:
        row=next(r for r in csv.DictReader(f) if r['file']=='hydraulic.zip')
    path=dest/row['file']
    if not path.exists():urlretrieve(row['url'],path)
    if sha(path)!=row['sha256']:raise ValueError('UCI source digest differs')
    hydraulic(dest).to_csv(dest/'hydraulic.csv',index=False)
if __name__=='__main__':prepare(Path(sys.argv[1]))
