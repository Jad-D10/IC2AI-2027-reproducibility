"""Audit released files against the study and earlier artifact inventories."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PRIOR = HERE/"previous"


def read_table(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def inventory(path):
    pairs = [r.split("  ",1) for r in path.read_text().splitlines()]
    result = {p:h for h,p in pairs}
    assert len(pairs)==len(result)
    return result


def custody(prior):
    old = inventory(PRIOR/"SHA256SUMS")
    files = read_table(PRIOR/"checkout.csv")
    assert len(old)==len(files)==282 and set(old)=={r["path"] for r in files}
    actual = inventory(ROOT/"SHA256SUMS")
    changes = set()
    normalized = 0
    if prior is not None:
        assert (prior/"SHA256SUMS").read_bytes()==(PRIOR/"SHA256SUMS").read_bytes()
    for r in files:
        p = r["path"]
        digest = r["checkout_sha256"]
        assert p in actual
        if actual[p]!=digest:
            assert p in ("README.md","replay/manifest.json","replay/run_archive_checks.py") or p.startswith("replay/bundles/"), p
            changes.add(p)
        mode = r["to_previous_manifest"]
        assert mode in ("exact","LF_to_CRLF")
        assert (mode=="exact")== (digest==old[p])
        normalized += mode=="LF_to_CRLF"
        source = None
        if prior is not None:
            source = prior/p
        elif p not in changes:
            source = ROOT/p
        elif p in ("README.md","replay/manifest.json"):
            source = PRIOR/("README.md" if p=="README.md" else "replay-manifest.json")
        if source is not None:
            data = source.read_bytes()
            assert sha(data)==digest,p
            if mode=="LF_to_CRLF":
                assert b"\r" not in data and b"\n" in data and b"\0" not in data
                data.decode("utf-8")
                data = data.replace(b"\n",b"\r\n")
            assert sha(data)==old[p],p
    assert normalized==126
    before = json.loads((PRIOR/"replay-manifest.json").read_text())
    now = json.loads((ROOT/"replay/manifest.json").read_text())
    assert before["archives"].keys()==now["archives"].keys()
    for manifest,index in ((before,old),(now,actual)):
        for bundle in manifest["archives"].values():
            for part in bundle["parts"]:
                assert part["sha256"]==index["replay/bundles/"+part["name"]]
    a,b = before["files"],now["files"]
    assert a.keys()==b.keys() and len(a)==2225
    edited = {r["path"]:r for r in read_table(HERE/"legacy-redactions.csv")}
    assert {n for n in a if a[n]!=b[n]}==set(edited)
    for n,r in edited.items():
        assert b[n]["redacted"] and b[n]["original_sha256"]==a[n]["original_sha256"]
        assert b[n]["archive"]==a[n]["archive"]
        assert r["previous_sha256"]==a[n]["sha256"] and r["release_sha256"]==b[n]["sha256"]
        if n.endswith(".csv"):
            assert n in {"ic2ai/checks/job_a/evidence/manifest.csv","ic2ai/campaign8/comparison/accounting/meters.csv"}
        else:
            assert n.endswith((".md",".py","/SHA256SUMS","/provenance.json",".txt"))
    print("Verified prior inventory and",len(a),"member identities including",len(edited),"documented release edits")
    if prior is not None:
        print("Verified all",len(files),"original checkout hashes and historical manifest hashes,",normalized,"using CRLF serialization")


def studies():
    records = read_table(HERE/"studies/files.csv")
    pins = json.loads((HERE/"studies/pins.json").read_text())
    restored = json.loads((ROOT/"replay/manifest.json").read_text())["files"]
    for label in ("rq1","rq2"):
        m = inventory(HERE/"studies"/(label+".sha256"))
        metadata = pins[label]
        assert sha((HERE/"studies"/(label+".sha256")).read_bytes()) == metadata["study_manifest_sha256"]
        assert m["DESIGN.md"] == metadata["design_sha256"]
        for key, digest in metadata["method_sources_sha256"].items():
            if key in restored:
                assert digest == restored[key]["original_sha256"]
        for relative, source in metadata["external_inputs_bundled"].items():
            local = ROOT/"sensitivities"/label/relative
            assert sha(local.read_bytes()) == source["sha256"]
            if source["source"] in restored:
                assert source["sha256"] == restored[source["source"]]["original_sha256"]
        for folder, freeze in metadata["frozen_before_assessment"].items():
            for name in freeze["files"]:
                artifact = ROOT/"sensitivities"/label/folder/name
                assert sha(artifact.read_bytes()) == m[folder+"/"+name]
        rows = [r for r in records if r["study"]==label]
        assert len(rows)==len(m)
        assert {r["source_path"]:r["source_sha256"] for r in rows}==m
        for r in rows:
            p = r["source_path"]
            status = r["status"]
            if p.endswith((".csv",".gz",".npz",".json",".pdf",".png")):
                assert status=="identical",p
            if status=="omitted":
                assert p.endswith((".md",".txt")) and not r["release_file"] and not r["release_sha256"]
                continue
            dst = ROOT/r["release_file"]
            assert dst.resolve().is_relative_to(ROOT/"sensitivities"/label)
            digest = sha(dst.read_bytes())
            assert digest==r["release_sha256"],p
            assert status==("identical" if digest==m[p] else "edited")
        print(label,dict(Counter(r["status"] for r in rows)))


def headline():
    d=ROOT/"sensitivities"
    rows=read_table(d/"rq1/evidence/tables/paired.csv")
    changes=read_table(d/"rq1/evidence/tables/changes.csv")
    def primary(r):
        return (r["first"],r["base"],r["metric"],r["rule"])==("ABS-M","ABS-S","Jt","joint")
    def values(r,key):
        return tuple(round(float(r[k]),2) for k in key)
    q1={(r["panel"],r["procedure"]):(int(r["splits"]),*values(r,["point","lo","hi"])) for r in rows
        if primary(r) and r["scope"]=="own" and r["procedure"] in ("EE","TT")}
    assert q1=={("T1","EE"):(14,-5.60,-9.09,-1.92),("T2","EE"):(14,-5.61,-8.95,-2.06),
                ("T1","TT"):(16,-2.18,-4.69,.45),("T2","TT"):(16,-2.48,-4.78,.06)}
    delta={r["panel"]:(int(r["splits"]),*values(r,["point","lo","hi"])) for r in changes
           if primary(r) and r["scope"]=="common" and r["change"]=="TT-EE"}
    assert delta=={"T1":(12,3.79,-1.06,8.33),"T2":(12,3.51,-1.29,8.11)}
    print("Matched RQ1 estimates and changes",q1,delta)
    r2=d/"rq2/full"
    q2={(r["panel"],r["delay_ms"]):values(r,["I","I_lo","I_hi"]) for r in read_table(r2/"interactions.csv")
        if (r["arm"],r["law"],r["contrast"])==("screened","all","I_R")}
    assert q2=={("A","0"):(2.05,1.26,3.02),("B","0"):(2.04,1.47,2.81),
                ("A","8"):(3.04,2.06,4.14),("B","8"):(3.01,2.20,3.92)}
    budget={r["arm"]:r for r in read_table(r2/"budget.csv") if r["law"]==r["policy"]=="all"}
    assert all(int(r["proposals"])==115920 and int(r["fits"])==240 for r in budget.values())
    assert [int(budget["screened"][k]) for k in ("rejected","infeasible","unstable0","unstable8")]==[44313,0,0,0]
    assert int(budget["baseline"]["unstable8"])==79
    print("Screened RQ2 interactions",q2)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Python assertions required")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior",type=Path)
    args=parser.parse_args()
    custody(args.prior)
    studies()
    headline()
