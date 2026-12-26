"""Replay every archived synthetic grid decision without fitting or solving.
Usage: python study/c20/replay_cards.py ../results_C19 ../results_C20
For public reproduction, generate results_C19 with study/c19/run_bench.py first.
"""
import argparse,csv,json
from pathlib import Path
from unittest.mock import patch
from mcsa.audit_card import reissue_bundle,verify_bundle

def run(src,dst):
    src,dst=Path(src),Path(dst);dst.mkdir(parents=True,exist_ok=True)
    entries={}
    for line in (src/"bundles.jsonl").open():
        o=json.loads(line);k=(o["id"],o["j"]+1)
        if k in entries:raise ValueError("duplicate proof")
        entries[k]=o["bundle"]
    assert len(entries)==240
    unique=set();expected=set();matches=0
    with patch("mcsa.audit_card.reliability_window",side_effect=AssertionError("optimization invoked")):
        migrated={}
        for k,b in entries.items():
            assert verify_bundle(b)
            c=b["card"];migrated[k]=reissue_bundle(b,c["tau"],c["xi"])
            assert verify_bundle(migrated[k])
        for row in csv.DictReader((src/"evaluations.csv").open()):
            k=(row["case"],int(row["query"]));key=(*k,row["tau"],row["xi"])
            assert key not in expected;expected.add(key)
            old=migrated[k];b=reissue_bundle(old,row["tau"],row["xi"])
            assert verify_bundle(b)
            c=b["card"]
            for a in ("query_sha256","proof_sha256"):
                assert c[a]==old["card"][a]
            assert b["window"]==old["window"]
            assert all(str(c["decisions"][a])==row[a] for a in c["decisions"])
            assert c["report_sha256"] not in unique
            unique.add(c["report_sha256"]);matches+=1
            if matches%720==0:print(f"{matches} / 4320 reissued",flush=True)
    assert matches==4320 and len(unique)==4320
    summary={"window_proofs":len(entries),"reissued_and_verified":matches,"decision_matches":matches,
             "unique_report_sha256":len(unique),"proof_and_query_identity_preserved":matches,
             "optimization_calls":0,"data_refits":0,
             "card_schema":"mcsa-audit-card/1.1",
             "hash_scope":"Canonical Python JSON content identity, not signature or physical-data authentication."}
    (dst/"offline_reissue_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("src");p.add_argument("dst");a=p.parse_args();run(a.src,a.dst)
