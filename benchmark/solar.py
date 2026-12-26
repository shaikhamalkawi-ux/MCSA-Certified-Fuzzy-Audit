"""Compatibility entry point for the corrected inverter-based preparation."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"study"))
from solar_quality import prepare
if __name__=="__main__":
    raw,out=map(Path,sys.argv[1:])
    if out.name!='solar.csv':raise ValueError("Use benchmark/solar.py native OUT/solar.csv")
    prepare(raw,out.parent)
