#!/usr/bin/env python3
"""Supplementary Table S3: motif frequency at AR-repressed versus AR-activated sites.

HOMER known-motif results (-size 100) for A(I), A(II), R(I), R(II). For every
motif the proportion of sites carrying it is compared between R and A by
two-sided Fisher exact test, Benjamini-Hochberg adjusted across motifs within
each comparison. Motifs significant in at least one comparison are tabulated.
"""
import csv, re
from pathlib import Path
import numpy as np
from scipy import stats
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.section import WD_ORIENT

ROOT = Path("${PROJECT_ROOT}/HOMER_AI_RII_AII_RII")
OUT = Path("${PROJECT_ROOT}")

def load(s):
    p = ROOT / f"HOMER_{s}_100kb" / "knownResults.txt"
    rows = {}
    with open(p) as fh:
        hdr = fh.readline().split("\t")
        n_t = int(re.search(r"of (\d+)", hdr[5]).group(1))
        for r in csv.reader(fh, delimiter="\t"):
            if len(r) < 9: continue
            rows[r[0]] = dict(tgt=round(float(r[5])), pct=float(r[6].rstrip("%")),
                              pct_bg=float(r[8].rstrip("%")), n=n_t, q=float(r[4]))
    return rows

D = {s: load(s) for s in ("AI", "AII", "RI", "RII")}
common = set(D["AI"]) & set(D["AII"]) & set(D["RI"]) & set(D["RII"])

def bh(p):
    p = np.asarray(p); o = np.argsort(p); r = np.empty_like(o)
    r[o] = np.arange(1, len(p) + 1)
    q = p * len(p) / r
    q_sorted = np.minimum.accumulate(q[o][::-1])[::-1]
    out = np.empty_like(q); out[o] = np.minimum(q_sorted, 1.0)
    return out

recs = []
for m in sorted(common):
    row = {"motif": m}
    for tag, (rs, as_) in (("6h", ("RI", "AI")), ("24h", ("RII", "AII"))):
        r, a = D[rs][m], D[as_][m]
        orr, p = stats.fisher_exact([[r["tgt"], r["n"] - r["tgt"]],
                                     [a["tgt"], a["n"] - a["tgt"]]])
        row.update({f"pctR_{tag}": r["pct"], f"pctA_{tag}": a["pct"],
                    f"or_{tag}": orr, f"p_{tag}": p,
                    f"RoverA_{tag}": (r["pct"] / a["pct"]) if a["pct"] > 0 else float("inf"),
                    f"foldR_{tag}": r["pct"] / max(r["pct_bg"], 1e-9),
                    f"foldA_{tag}": a["pct"] / max(a["pct_bg"], 1e-9),
                    f"homerq_R_{tag}": r["q"], f"homerq_A_{tag}": a["q"]})
    recs.append(row)
for tag in ("6h", "24h"):
    qs = bh([r[f"p_{tag}"] for r in recs])
    for r, q in zip(recs, qs): r[f"q_{tag}"] = q

sig = [r for r in recs if min(r["q_6h"], r["q_24h"]) < 0.05]
sig.sort(key=lambda r: -max(abs(np.log2(max(r["or_6h"], 1e-9))),
                            abs(np.log2(max(r["or_24h"], 1e-9)))))
print(f"{len(common)} motifs tested, {len(sig)} significant (BH q < 0.05) in at least one comparison")

with open(OUT / "motif_stats" / "TableS3_motif_R_vs_A.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(recs[0]), delimiter="\t"); w.writeheader(); w.writerows(sig)

# ---- Word table ----
doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = sec.page_height, sec.page_width
sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Inches(0.5)
st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(9)

h = doc.add_paragraph(); r = h.add_run("Table S3. Motif frequency at AR-repressed versus AR-activated sites")
r.bold = True; r.font.size = Pt(12)
cap = doc.add_paragraph()
def para(text):
    q = doc.add_paragraph(); r = q.add_run(text); r.font.size = Pt(9)
    q.paragraph_format.space_after = Pt(6)

para("HOMER known-motif results (findMotifsGenome.pl, hg19, 100 bp windows) for A(I), A(II), R(I) and R(II) sites. "
     "For each motif the percentage of sites containing the motif is compared between the AR-repressed and the "
     "AR-activated set of the same time point by two-sided Fisher's exact test on the counts of sites with and "
     "without the motif. Columns are grouped by time point: R(I) versus A(I) (6 hours) and R(II) versus A(II) (24 hours).")
para("R/A is the ratio of the two percentages, that is, how many times more often the motif occurs at AR-repressed "
     "than at AR-activated sites. OR is the odds ratio from that test, that is, the odds of a site containing the motif in the AR-repressed set "
     "divided by the odds in the AR-activated set. An odds ratio of 2 means the motif is twice as likely to be present "
     "at an AR-repressed site as at an AR-activated site, and a value below 1 indicates a motif that is more frequent "
     "at AR-activated sites. p is the raw Fisher p-value and q is the Benjamini-Hochberg adjusted value across all "
     "motifs tested within that time point.")
para("The fold columns are each set's own enrichment over its GC-matched genomic background as reported by HOMER "
     "(percentage of target sites with the motif divided by percentage of background sequences with the motif). These "
     "are given for reference only and are not used for the comparison, because HOMER computes them against a "
     "set-specific background and its enrichment p-values scale with the number of sites, so they cannot be compared "
     "between sets of different size.")
para(f"{len(common)} motifs were tested; the {len(sig)} significant in at least one comparison are listed, ordered by "
     "effect size. HOMER includes several matrices for some factors, so a motif family may appear in more than one row.")

cols = ["Motif", "% R(I)", "% A(I)", "R/A", "OR", "p", "q", "fold R(I)", "fold A(I)",
        "% R(II)", "% A(II)", "R/A", "OR", "p", "q", "fold R(II)", "fold A(II)"]
t = doc.add_table(rows=1, cols=len(cols)); t.style = "Table Grid"
for c, name in zip(t.rows[0].cells, cols):
    p = c.paragraphs[0]; run = p.add_run(name); run.bold = True; run.font.size = Pt(8.5)

def fmt_q(q): return "<1e-300" if q == 0 else f"{q:.1e}" if q < 0.001 else f"{q:.3f}"
for rec in sig:
    cells = t.add_row().cells
    vals = [re.sub(r"/.*", "", rec["motif"])[:40],
            f'{rec["pctR_6h"]:.1f}', f'{rec["pctA_6h"]:.1f}',
            ("-" if rec["RoverA_6h"] == float("inf") else f'{rec["RoverA_6h"]:.2f}'),
            f'{rec["or_6h"]:.2f}',
            fmt_q(rec["p_6h"]), fmt_q(rec["q_6h"]),
            f'{rec["foldR_6h"]:.1f}', f'{rec["foldA_6h"]:.1f}',
            f'{rec["pctR_24h"]:.1f}', f'{rec["pctA_24h"]:.1f}',
            ("-" if rec["RoverA_24h"] == float("inf") else f'{rec["RoverA_24h"]:.2f}'),
            f'{rec["or_24h"]:.2f}',
            fmt_q(rec["p_24h"]), fmt_q(rec["q_24h"]),
            f'{rec["foldR_24h"]:.1f}', f'{rec["foldA_24h"]:.1f}']
    for c, v in zip(cells, vals):
        p = c.paragraphs[0]; run = p.add_run(v); run.font.size = Pt(8)
doc.save(OUT / "AR_repression_TableS3_motif_R_vs_A.docx")
print("wrote AR_repression_TableS3_motif_R_vs_A.docx and motif_stats/TableS3_motif_R_vs_A.tsv")
