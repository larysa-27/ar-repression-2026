#!/usr/bin/env python3
"""UGT2B15 qPCR dose-response (Enz / DHT) in LNCaP cells, normalized to GAPDH.
Parses 6-23-26_data_LNCaP.xls (Sheet1), computes per-sample dCt/fold-change,
runs one-way ANOVA + Welch t-test vs DMSO (Holm-adjusted), and makes a barplot
with individual points in the same style as the VCaP figure."""
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats

HERE = "RT-PCR_raw_Shaoyong_VC_LN_UGT2B15_DHT_doses"
df = pd.read_excel(f"{HERE}/6-23-26_data_LNCaP.xls", sheet_name="Sheet1", header=1)
d = df.iloc[:, :4].copy(); d.columns = ['well','sample','target','ct']
d = d.dropna(subset=['well']); d['ct'] = pd.to_numeric(d['ct'], errors='coerce')

# per-well GAPDH & UGT2B15 -> dCt; average technical duplicates per sample
w = d.pivot_table(index=['well','sample'], columns='target', values='ct',
                  aggfunc='first').reset_index()
w['dCt'] = w['UGT2B15'] - w['GAPDH']
w['num'] = w['sample'].str.extract(r'(\d+)').astype(int)
per = w.groupby('num').agg(dCt=('dCt','mean')).reset_index().sort_values('num')

order = ['DMSO','Enz 100nM','Enz 1uM','Enz 10uM',
         'DHT 10pM','DHT 100pM','DHT 1nM','DHT 10nM']
per['treatment'] = pd.Categorical(sum([[g]*3 for g in order], []), order, ordered=True)
per['RNA'] = 2**(-per['dCt'])
dmso_mean = per.loc[per.treatment=='DMSO','RNA'].mean()
per['fold'] = per['RNA'] / dmso_mean

# ---- Statistics: Welch's t-test each treatment vs DMSO (dCt), Holm-adjusted ----
groups = {g: per.loc[per.treatment==g,'dCt'].values for g in order}
F, p_anova = stats.f_oneway(*groups.values())
others = [g for g in order if g != 'DMSO']
p_raw = {g: stats.ttest_ind(groups[g], groups['DMSO'], equal_var=False).pvalue for g in others}
ranked = sorted(others, key=lambda g: p_raw[g]); m = len(ranked); run = 0.0; p_holm = {}
for i, g in enumerate(ranked):
    run = max(run, min((m - i) * p_raw[g], 1.0)); p_holm[g] = run
pvals = p_holm

def stars(p):
    return '****' if p<1e-4 else '***' if p<1e-3 else '**' if p<1e-2 else '*' if p<0.05 else 'ns'

print("=== UGT2B15 / GAPDH — LNCaP dose response ===")
print(f"One-way ANOVA (dCt): F={F:.2f}, p={p_anova:.2e}")
print("Pairwise: Welch's t-test vs DMSO (on dCt); Holm-adjusted across 7 tests\n")
print(f"{'group':<11}{'n':>2}  {'fold(vsDMSO)':>13}  {'meandCt':>8}  {'Welch p':>10}  {'Holm p':>10}  sig")
for g in order:
    sub = per[per.treatment==g]; fm, dm, n = sub.fold.mean(), sub.dCt.mean(), len(sub)
    if g=='DMSO':
        print(f"{g:<11}{n:>2}  {fm:>13.3f}  {dm:>8.2f}  {'(control)':>10}")
    else:
        print(f"{g:<11}{n:>2}  {fm:>13.4f}  {dm:>8.2f}  {p_raw[g]:>10.2e}  {p_holm[g]:>10.2e}  {stars(p_holm[g])}")

# ---- Plot (same style as VCaP) ----
grey = '#9aa0a6'
blues   = ['#9ecae1','#4292c6','#08519c']
orchids = ['#f0b6e8','#d968c9','#a5399a','#6d1f66']
colors = [grey] + blues + orchids

means = [per.loc[per.treatment==g,'fold'].mean() for g in order]
sems  = [per.loc[per.treatment==g,'fold'].sem()  for g in order]

fig, ax = plt.subplots(figsize=(6.2,4.4))
xpos = np.arange(len(order)) * 0.7
ax.bar(xpos, means, yerr=sems, width=0.42, color=colors,
       edgecolor='#333', linewidth=0.8, capsize=3,
       error_kw=dict(elinewidth=1.1, ecolor='#333'), zorder=2)

rng = np.random.default_rng(7)
for i,g in enumerate(order):
    y = per.loc[per.treatment==g,'fold'].values
    jitter = rng.uniform(-0.09,0.09,size=len(y))
    ax.scatter(xpos[i]+jitter, y, s=26, color='white', edgecolor='#222',
               linewidth=0.9, zorder=3)

ymax = max(means[i]+sems[i] for i in range(len(order)))
for i,g in enumerate(order):
    if g=='DMSO': continue
    s = stars(pvals[g])
    ax.text(xpos[i], means[i]+sems[i]+0.03, s, ha='center', va='bottom',
            fontsize=13 if s!='ns' else 11, fontweight='bold' if s!='ns' else 'normal')

ax.set_xticks(xpos)
ax.set_xticklabels(['DMSO','100 nM','1 µM','10 µM','10 pM','100 pM','1 nM','10 nM'],
                   fontsize=12, rotation=45, ha='right')
ax.set_ylabel('UGT2B15 mRNA\n(rel. to GAPDH, DMSO = 1)', fontsize=13)
ax.tick_params(axis='y', labelsize=12)
ax.set_title('UGT2B15 — Enzalutamide vs DHT (LNCaP)', fontsize=13, fontweight='bold')
ax.set_ylim(0, ymax*1.18)
ax.set_xlim(xpos[0]-0.5, xpos[-1]+0.5)
for sp in ['top','right']: ax.spines[sp].set_visible(False)
ax.tick_params(axis='x', length=0)
ax.axhline(1.0, color=grey, lw=0.8, ls='--', zorder=1)

ax.annotate('Enzalutamide', xy=(xpos[2],-0.30), xycoords=('data','axes fraction'),
            ha='center', fontsize=12, color='#08519c', fontweight='bold')
ax.annotate('DHT', xy=(xpos[5]+0.35,-0.30), xycoords=('data','axes fraction'),
            ha='center', fontsize=12, color='#a5399a', fontweight='bold')

legend = [Patch(facecolor=grey, edgecolor='#333', label='Vehicle (DMSO)'),
          Patch(facecolor=blues[1], edgecolor='#333', label='Enzalutamide (↑ dose)'),
          Patch(facecolor=orchids[2], edgecolor='#333', label='DHT (↑ dose)')]
ax.legend(handles=legend, frameon=False, fontsize=10, loc='upper right')
fig.text(0.5, -0.13, "n=3 biological reps; error bars = SEM.  "
         "Welch's t-test vs DMSO, Holm-adjusted: *p<.05  **<.01  ***<.001  ****<.0001",
         ha='center', va='top', fontsize=8, color='#555')

plt.tight_layout()
base = f"{HERE}/UGT2B15_dose_response_LNCaP"
plt.savefig(base + ".png", dpi=200, bbox_inches='tight')
plt.savefig(base + ".pdf", bbox_inches='tight')
print("\nsaved:", base + ".png")
print("saved:", base + ".pdf")
