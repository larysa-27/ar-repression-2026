#!/usr/bin/env python3
"""Venn: ENZ-specific genes vs genes near ENZ-unique AR binding sites (±50 kb),
with the overlapping genes listed beside it (Hallmark Cholesterol genes in colour).
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "plots_ARD"; OUT.mkdir(exist_ok=True)
WINDOW = 50000
INK = "#000000"; BOLD = "bold"; SURFACE = "#ffffff"
C_SITES = "#4FA3A0"    # teal  — genes near ENZ-unique AR sites
C_SPEC  = "#FF6699"    # pink  — ENZ-specific genes
C_CHOL  = "#0E7C74"    # cholesterol-hallmark genes in the overlap list

anno = list(csv.DictReader(open(ROOT/"ARdht_ARenz_VCaP_plot_3regions/unique_fl_Enza_VCaP_anno.txt",
                                encoding="latin-1"), delimiter="\t"))
kd = [k for k in anno[0] if k.startswith("Distance to TSS")][0]
kg = [k for k in anno[0] if k.startswith("Gene Name")][0]
spec = {l.strip() for l in open(ROOT/"CS_Enz_specific_207genes.txt") if l.strip()}

def tested(f):
    return {r["gene_name"] for r in csv.DictReader(open(ROOT/"9DK3P7_results/deseq2"/f))
            if r["gene_name"] and r["log2FoldChange"] not in ("", "NA")}
bg = tested("CS_Enz_vs_DMSO.deseq2.csv") & tested("CS_ARD_vs_DMSO.deseq2.csv") & tested("CS_ARD_vs_Enz.deseq2.csv")

near = {r[kg] for r in anno if r[kd] not in ("", "NA") and abs(int(float(r[kd]))) <= WINDOW and r[kg]} & bg
spec_bg = spec & bg
ov = sorted(spec_bg & near)
a, b = len(spec_bg - near), len(near - spec_bg)
p = fisher_exact([[len(ov), len(near)-len(ov)],
                  [len(spec_bg)-len(ov), len(bg)-len(near)-len(spec_bg)+len(ov)]], alternative="greater")[1]
exp = len(near) * len(spec_bg) / len(bg)

CHOL = set("FDPS STARD4 MVK ACSS2 ECH1 CYP51A1 LSS SREBF2 ACTG1 SCD FASN DHCR7 FDFT1 LGMN".split())

fig, axv = plt.subplots(figsize=(7.4, 5.6), facecolor=SURFACE)
axv.set_facecolor(SURFACE); axv.set_xlim(0, 1); axv.set_ylim(0, 1); axv.axis("off")

from matplotlib.patches import Circle
C_SPEC_G = "#0E9594"   # green  (Enz, as on the PCA)
C_SITE_P = "#B14BD8"   # purple (as on the PCA)
r_small, r_big = 0.185, 0.305
cx_s, cx_b = 0.33, 0.66
axv.add_patch(Circle((cx_s, 0.50), r_small, facecolor=C_SPEC_G, alpha=0.55, edgecolor="#7a7a7a", lw=1.4, zorder=3))
axv.add_patch(Circle((cx_b, 0.50), r_big,   facecolor=C_SITE_P, alpha=0.45, edgecolor="#7a7a7a", lw=1.4, zorder=2))
axv.text(0.215, 0.50, f"{len(spec_bg)-len(ov)}",  fontsize=21, fontweight=BOLD, color=INK, ha="center", va="center", zorder=5)
axv.text(0.415, 0.50, f"{len(ov)}",               fontsize=24, fontweight=BOLD, color=INK, ha="center", va="center", zorder=5)
axv.text(0.75,  0.50, f"{len(near)-len(ov):,}",   fontsize=21, fontweight=BOLD, color=INK, ha="center", va="center", zorder=5)
axv.text(0.26, 0.80, f"ENZ-specific\ngenes\nn = {len(spec_bg)}", fontsize=14.5, fontweight=BOLD,
         color="#0b7a7a", ha="center", va="bottom")
axv.text(0.73, 0.86, f"Genes near ENZ-unique\nAR sites (±50 kb)\nn = {len(near):,}",
         fontsize=14.5, fontweight=BOLD, color="#8f3bb0", ha="center", va="bottom")
axv.text(0.5, 0.09, f"{len(ov)} observed vs {exp:.0f} expected\n{len(ov)/exp:.2f}-fold, p = {p:.1e}",
         fontsize=14, fontweight=BOLD, color=INK, ha="center")

stem = OUT/"ENZunique_vs_Enz_specific_venn"
fig.savefig(f"{stem}.png", dpi=300, facecolor=SURFACE); fig.savefig(f"{stem}.pdf", facecolor=SURFACE)
with open(f"{stem}.tsv", "w") as fh:
    fh.write("gene\tin_Hallmark_Cholesterol\n")
    for g in ov: fh.write(f"{g}\t{'yes' if g in CHOL else 'no'}\n")
print(f"overlap {len(ov)}  expected {exp:.1f}  fold {len(ov)/exp:.2f}  p {p:.3g} -> {stem}.png")
