"""Cd, Cl i Strouhal iz istorije sila; poredi sa Schafer-Turek testom 2D-2."""
import csv, math
print("D,cd_max,cl_max,st")
for name, ny in (("D20", 84), ("D30", 125), ("D40", 166)):
    rows = [(int(r["korak"]), float(r["cd"]), float(r["cl"]))
            for r in csv.DictReader(open(f"results/sile_{name}.csv"))]
    rows = rows[len(rows) * 7 // 10:]          # samo ustaljeni deo
    d, um = (ny - 2) / 4.1, 2 / 3 * 0.1
    mean = sum(r[2] for r in rows) / len(rows)
    up = []                                    # preseci navise kroz srednju vrednost
    for (s0, _, a), (s1, _, b) in zip(rows, rows[1:]):
        if a < mean <= b:
            up.append(s0 + (s1 - s0) * (mean - a) / (b - a))
    st = d * (len(up) - 1) / (up[-1] - up[0]) / um if len(up) > 1 else math.nan
    print(f"{d:.0f},{max(r[1] for r in rows):.4f},{max(r[2] for r in rows):.4f},{st:.4f}")
