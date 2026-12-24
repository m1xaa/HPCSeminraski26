"""Sazetak merenja: medijana, najbolje i rasipanje po konfiguraciji."""
import csv, statistics as st
from collections import defaultdict
d = defaultdict(list); wt = defaultdict(list)
for r in csv.DictReader(open("results/merenja.csv")):
    k = (r["eksperiment"], r["kernel"], int(r["nx"]), int(r["ny"]), r["oznaka"])
    if k[0] == "simd":
        k = (k[0], "-", *k[2:])
    d[k].append(float(r["mlups"]))
    if r["cekanje_proc"]:
        wt[k].append(float(r["cekanje_proc"]))
with open("results/sazetak.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow("eksperiment kernel nx ny oznaka medijana najmanje najvece cekanje_proc".split())
    for k, v in d.items():
        w.writerow([*k, *(round(x, 1) for x in (st.median(v), min(v), max(v))),
                    round(st.median(wt[k]), 1) if k in wt else ""])
