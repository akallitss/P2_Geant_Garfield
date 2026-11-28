#!/usr/bin/env python3
"""collect_meshscan.py -- gather the mesh-scan job logs (make_meshscan_dag.sh)
into CSVs.

    python3 scripts/garfield/collect_meshscan.py condor_meshscan -o <outdir>

Reads condor_meshscan/<mesh>_vm<V>_E<E>_<gas>.out and writes
  meshscan_transparency.csv  mesh,wire_um,opening_um,pitch_um,vm,E,gas,n,T,T_err,rkf,attached,wire
  meshscan_through.csv       mesh,...,vm,E,gas,n,pass,wire,t_mean,t_rms,t_q10,t_q50,t_q90,ibf,ibf_err,ibf_n,xy_rms
  meshscan_gain.csv          mesh,...,vm,E,gas,r,mean_gain,mean_lnG,sd_lnG,Eamp
  meshscan_field.csv         mesh,...,vm,E,emax,e999,e99,ez_pad_mean,ez_pad_rms
  meshscan_jobs.csv          name,done  (which jobs finished)
mesh = m<wire>_<opening> (um); pitch = wire + opening.
"""
import argparse
import csv
import re
from pathlib import Path

PAIR = re.compile(r"(\w+)=(\S+)(?:\s+\+-\s+(\S+))?")
NAME = re.compile(r"(m(\d+)_(\d+))_vm(\d+)_E(\d+)_(\w+)$")


def pairs(line):
    row = {}
    for k, v, err in PAIR.findall(line):
        row[k] = v
        if err:
            row[k + "_err"] = err
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("logdir")
    ap.add_argument("-o", "--outdir", default=".")
    a = ap.parse_args()
    tr, th, gn, fd, jobs = [], [], [], [], []
    for p in sorted(Path(a.logdir).glob("m*_vm*_E*_*.out")):
        m = NAME.match(p.stem)
        if not m:
            continue
        w, o = int(m.group(2)), int(m.group(3))
        base = {"mesh": m.group(1), "wire_um": w, "opening_um": o, "pitch_um": w + o,
                "vm": int(m.group(4)), "E": int(m.group(5)), "gas": m.group(6)}
        done = 0
        for line in p.read_text(errors="replace").splitlines():
            if line.startswith("TRANSPARENCY "):
                r = pairs(line)
                tr.append({**base, "n": r["n"], "T": r["micro"], "T_err": r["micro_err"],
                           "rkf": r["rkf"], "attached": r["attached"], "wire": r["wire"]})
            elif line.startswith("THROUGH "):
                r = pairs(line)
                th.append({**base, **{k: r[k] for k in (
                    "n", "pass", "wire", "attached_above", "n_pad", "t_mean", "t_rms",
                    "t_q10", "t_q50", "t_q90", "ibf", "ibf_err", "ibf_n", "xy_rms")}})
            elif line.startswith("GAIN "):
                r = pairs(line)
                gn.append({**base, **{k: r[k] for k in (
                    "r", "reached", "mean_gain", "mean_lnG", "sd_lnG", "Eamp")}})
            elif line.startswith("FIELD "):
                r = pairs(line)
                fd.append({**base, **{k: r[k] for k in (
                    "emax", "e999", "e99", "ez_pad_mean", "ez_pad_rms")}})
            elif line.startswith("MESHSCAN_DONE"):
                done = 1
        jobs.append({"name": p.stem, "done": done})
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("transparency", tr), ("through", th), ("gain", gn),
                       ("field", fd), ("jobs", jobs)):
        if not rows:
            continue
        with open(out / f"meshscan_{name}.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    print(f"{sum(j['done'] for j in jobs)}/{len(jobs)} jobs done; "
          f"{len(tr)} transparency, {len(th)} through, {len(gn)} gain, {len(fd)} field rows")


if __name__ == "__main__":
    main()
