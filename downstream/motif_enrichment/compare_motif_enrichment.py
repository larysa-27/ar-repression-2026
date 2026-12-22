#!/usr/bin/env python3
"""Compare motif occurrence between AR-repressed and AR-activated site sets.

HOMER reports enrichment against its own GC-matched background separately for
each set, so p-values scale with set size and cannot be compared between sets.
Here the target sequences themselves are compared directly:
    Fisher exact on (sites with motif, sites without) for R versus A.
Also reports each set's enrichment over its own background (fold and odds
ratio) and the ratio of odds ratios, as an effect-size summary.
"""
import csv, math, re
from pathlib import Path
from scipy import stats

ROOT = Path("${PROJECT_ROOT}/HOMER_AI_RII_AII_RII")
SETS = {s: ROOT / f"HOMER_{s}_100kb" / "knownResults.txt" for s in ("AI", "AII", "RI", "RII")}

def load(path):
    rows = {}
    with open(path) as fh:
        hdr = fh.readline().split("\t")
        n_t = int(re.search(r"of (\d+)", hdr[5]).group(1))
        n_b = int(re.search(r"of (\d+)", hdr[7]).group(1))
        for r in csv.reader(fh, delimiter="\t"):
            if len(r) < 9: continue
            rows[r[0]] = dict(name=r[0], p=r[2], q=float(r[4]),
                              tgt=float(r[5]), pct_t=float(r[6].rstrip("%")),
                              bg=float(r[7]), pct_b=float(r[8].rstrip("%")),
                              n_t=n_t, n_b=n_b)
    return rows

D = {s: load(p) for s, p in SETS.items()}

KEY = ["FOXA1(Forkhead)/LNCAP", "FOXM1(Forkhead)", "NF1-halfsite(CTF)", "NF1(CTF)",
       "NF1:FOXA1(CTF,Forkhead)", "GATA3(Zf)/iTreg", "Gata2(Zf)", "ARE(NR)",
       "AR-halfsite(NR)", "ELF3(ETS)", "HOXB13(Homeobox)"]

def pick(d, frag):
    for k in d:
        if k.startswith(frag) or frag in k: return d[k]
    return None

def odds(a, n_a, b, n_b):
    return ((a + .5) / (n_a - a + .5)) / ((b + .5) / (n_b - b + .5))

out = []
print(f"{'motif':26} {'pair':10} {'%R':>7} {'%A':>7} {'OR R/A':>7} {'p (Fisher)':>12} "
      f"{'foldR':>6} {'foldA':>6} {'OR ratio':>9}")
for frag in KEY:
    for r_set, a_set in (("RI", "AI"), ("RII", "AII")):
        r, a = pick(D[r_set], frag), pick(D[a_set], frag)
        if not r or not a: continue
        tbl = [[round(r["tgt"]), r["n_t"] - round(r["tgt"])],
               [round(a["tgt"]), a["n_t"] - round(a["tgt"])]]
        orr, p = stats.fisher_exact(tbl)
        fr = r["pct_t"] / r["pct_b"]; fa = a["pct_t"] / a["pct_b"]
        or_r = odds(r["tgt"], r["n_t"], r["bg"], r["n_b"])
        or_a = odds(a["tgt"], a["n_t"], a["bg"], a["n_b"])
        short = re.sub(r"[/(].*", "", frag)[:25]
        print(f"{short:26} {r_set+' vs '+a_set:10} {r['pct_t']:6.1f}% {a['pct_t']:6.1f}% "
              f"{orr:7.2f} {p:12.2e} {fr:6.1f} {fa:6.1f} {or_r/or_a:9.2f}")
        out.append(dict(motif=r["name"], comparison=f"{r_set}_vs_{a_set}",
                        pct_R=r["pct_t"], pct_A=a["pct_t"], n_R=r["n_t"], n_A=a["n_t"],
                        odds_ratio_R_vs_A=orr, fisher_p=p,
                        fold_over_bg_R=fr, fold_over_bg_A=fa,
                        ratio_of_odds_ratios=or_r / or_a))
with open("motif_stats/motif_R_vs_A_enrichment.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
    w.writeheader(); w.writerows(out)
print("\nwrote motif_stats/motif_R_vs_A_enrichment.tsv")
