#!/usr/bin/env python3
"""p300 at strictly defined AR-regulated H3K27Ac regions, AR-bound vs no AR.

Repressed  = H3K27Ac down with DHT and up with ENZ
Activated  = H3K27Ac up with DHT and down with ENZ
"""
import csv
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
MAT = ROOT / "BAM_liquidator_matrices"
CONDS = ["DMSO", "Enz", "DHT"]
EPS = 1e-4

def load(s):
    rows = list(csv.DictReader(open(MAT / f"{s}_normalized_counts.tsv"), delimiter="\t"))
    return {c: np.array([np.mean([float(r[k]) for k in rows[0] if f"_p300_{c}_" in k]) for r in rows])
            for c in CONDS}

def star(p): return "****" if p<1e-4 else "***" if p<1e-3 else "**" if p<1e-2 else "*" if p<0.05 else "ns"

PAIRS = [("Rstrict_withAR_6h_w1kb","Rstrict_noAR_6h_w1kb","REPRESSED 6 h"),
         ("Rstrict_withAR_24h_w1kb","Rstrict_noAR_24h_w1kb","REPRESSED 24 h"),
         ("Astrict_withAR_6h_w1kb","Astrict_noAR_6h_w1kb","ACTIVATED 6 h"),
         ("Astrict_withAR_24h_w1kb","Astrict_noAR_24h_w1kb","ACTIVATED 24 h")]
out = []
for a, b, lab in PAIRS:
    da, db = load(a), load(b)
    print(f"\n================ {lab} ================")
    print(f"{'set':22} {'n':>5} {'DMSO':>8} {'Enz':>8} {'DHT':>8}   {'DHT/DMSO':>9} {'DHT/Enz':>8}")
    for name, d in ((a, da), (b, db)):
        print(f"{name:22} {len(d['DMSO']):5d} {np.median(d['DMSO']):8.4f} {np.median(d['Enz']):8.4f} "
              f"{np.median(d['DHT']):8.4f}   {np.median(d['DHT'])/np.median(d['DMSO']):9.2f} "
              f"{np.median(d['DHT'])/np.median(d['Enz']):8.2f}")

    print("  levels, AR+ vs AR- (Mann-Whitney):", end="")
    for c in CONDS:
        p = stats.mannwhitneyu(da[c], db[c], alternative="two-sided").pvalue
        print(f"  {c}: {np.median(da[c])/np.median(db[c]):.2f}x {star(p)}", end="")
        out.append([lab, f"level_{c}", "Mann-Whitney", np.median(da[c]), np.median(db[c]),
                    np.median(da[c])/np.median(db[c]), p])
    print()

    print("  treatment effect within set (paired Wilcoxon):")
    for name, d in ((a, da), (b, db)):
        line = f"    {name:22}"
        for c1, c2 in (("DMSO","Enz"), ("Enz","DHT"), ("DMSO","DHT")):
            p = stats.wilcoxon(d[c1], d[c2]).pvalue
            line += f"  {c1}->{c2}: {np.median(d[c2])/np.median(d[c1]):.2f}x {star(p)}"
            out.append([name, f"{c1}_vs_{c2}", "paired Wilcoxon", np.median(d[c1]), np.median(d[c2]),
                        np.median(d[c2])/np.median(d[c1]), p])
        print(line)

    print("  per-region loss, log2(DHT/DMSO) and log2(DHT/Enz):")
    for num, den, tag in (("DHT","DMSO","DHT/DMSO"), ("DHT","Enz","DHT/Enz")):
        lrs = {}
        for name, d in ((a, da), (b, db)):
            keep = (d[den] > EPS) & (d[num] > EPS)
            lrs[name] = (np.log2((d[num][keep]+EPS)/(d[den][keep]+EPS)), d[den][keep])
        p = stats.mannwhitneyu(lrs[a][0], lrs[b][0], alternative="two-sided").pvalue
        print(f"    {tag}: AR+ {np.median(lrs[a][0]):+.3f} ({2**np.median(lrs[a][0]):.2f}x, "
              f"{np.mean(lrs[a][0]<0):.0%} down)   AR- {np.median(lrs[b][0]):+.3f} "
              f"({2**np.median(lrs[b][0]):.2f}x, {np.mean(lrs[b][0]<0):.0%} down)   p={p:.3g} {star(p)}")
        out.append([lab, f"log2({tag}) AR+ vs AR-", "Mann-Whitney", np.median(lrs[a][0]),
                    np.median(lrs[b][0]), np.nan, p])
        if tag == "DHT/DMSO":   # basal-matched check
            allb = np.concatenate([lrs[a][1], lrs[b][1]]); edges = np.quantile(allb, np.linspace(0,1,6))
            seg = []
            for i in range(5):
                xa = lrs[a][0][(lrs[a][1]>=edges[i]) & (lrs[a][1]<edges[i+1])]
                xb = lrs[b][0][(lrs[b][1]>=edges[i]) & (lrs[b][1]<edges[i+1])]
                if len(xa)<15 or len(xb)<15: seg.append("  —"); continue
                pp = stats.mannwhitneyu(xa, xb, alternative="two-sided").pvalue
                seg.append(f"  Q{i+1}: {np.median(xa):+.2f}/{np.median(xb):+.2f} {star(pp)}")
            print("      basal-matched quintiles:" + "".join(seg))

with open(ROOT/"stats"/"strict_p300_comparisons_w1kb.tsv","w") as fh:
    fh.write("set_or_comparison\tcontrast\ttest\tvalue_1\tvalue_2\tratio\tp_value\n")
    for r in out: fh.write("\t".join(str(x) for x in r)+"\n")
print("\nwrote stats/strict_p300_comparisons_w1kb.tsv")
