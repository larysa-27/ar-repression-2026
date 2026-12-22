#!/usr/bin/env python3
"""p300 density at H3K27Ac regions with vs without AR (DR/NDR, DA/NDA).

Between-set comparisons: Mann-Whitney (different regions).
Within-set across treatments: paired Wilcoxon (same regions).
"""
import csv
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
MAT = ROOT / "BAM_liquidator_matrices"
COND = {"DMSO": "DMSO", "Enz": "Enz", "DHT": "DHT"}

def load(set_name):
    """Return dict condition -> per-region mean of the three replicates."""
    rows = list(csv.DictReader(open(MAT / f"{set_name}_normalized_counts.tsv"), delimiter="\t"))
    out = {}
    for cond in COND:
        cols = [k for k in rows[0] if f"_p300_{cond}_" in k]
        out[cond] = np.array([np.mean([float(r[c]) for c in cols]) for r in rows])
    out["width"] = np.array([int(r["stop"]) - int(r["start"]) for r in rows])
    return out

def star(p): return "****" if p<1e-4 else "***" if p<1e-3 else "**" if p<1e-2 else "*" if p<0.05 else "ns"

pairs = [("DR_6h","NDR_6h"), ("DR_24h","NDR_24h"), ("DA_6h","NDA_6h"), ("DA_24h","NDA_24h")]
data = {s: load(s) for p in pairs for s in p}

print("=== p300 density (reads per million per bp), median per region set ===")
print(f"{'set':9} {'n':>6} {'width':>7} {'DMSO':>9} {'Enz':>9} {'DHT':>9}  {'DHT/DMSO':>9}")
for s, d in data.items():
    print(f"{s:9} {len(d['DMSO']):6d} {int(np.median(d['width'])):7d} "
          f"{np.median(d['DMSO']):9.4f} {np.median(d['Enz']):9.4f} {np.median(d['DHT']):9.4f} "
          f"{np.median(d['DHT'])/np.median(d['DMSO']):9.2f}")

print("\n=== AR-bound vs non-AR within each condition (two-sided Mann-Whitney) ===")
rows_out = []
for a, b in pairs:
    for cond in COND:
        x, y = data[a][cond], data[b][cond]
        p = stats.mannwhitneyu(x, y, alternative="two-sided").pvalue
        fold = np.median(x) / np.median(y)
        print(f"  {cond:5} {a:8} vs {b:8}  median {np.median(x):.4f} vs {np.median(y):.4f}"
              f"  ({fold:.2f}x)  p={p:.3g} {star(p)}")
        rows_out.append([f"{a}_vs_{b}", cond, "Mann-Whitney", np.median(x), np.median(y), fold, p])
    print()

print("=== treatment effects within each set (paired Wilcoxon across regions) ===")
for s, d in data.items():
    line = f"  {s:9}"
    for c1, c2 in (("DMSO","Enz"), ("Enz","DHT"), ("DMSO","DHT")):
        p = stats.wilcoxon(d[c1], d[c2]).pvalue
        line += f"  {c1}v{c2}: {np.median(d[c2])/np.median(d[c1]):.2f}x {star(p)}"
        rows_out.append([s, f"{c1}_vs_{c2}", "paired Wilcoxon", np.median(d[c1]), np.median(d[c2]),
                         np.median(d[c2])/np.median(d[c1]), p])
    print(line)

with open(ROOT / "stats" / "DR_NDR_p300_comparisons.tsv", "w") as fh:
    fh.write("comparison\tcondition_or_contrast\ttest\tmedian_1\tmedian_2\tratio\tp_value\n")
    for r in rows_out:
        fh.write("\t".join(str(x) for x in r) + "\n")
print("\nwrote stats/DR_NDR_p300_comparisons.tsv")
