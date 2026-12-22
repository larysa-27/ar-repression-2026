#!/usr/bin/env python3
"""Statistics for Figure 8E/F: GRO-seq nascent transcription at genes near
A(I)/R(I) (panel E) and A(II)/R(II) (panel F) sites, VCaP, GSE84432.

Reported strand-specifically, matching the figure: the plus-strand panels are
built from the plus-strand bigWigs over the *_plus_genes BEDs and the
minus-strand panels from the minus-strand bigWigs over the *_minus_genes BEDs.
Pooled values are given last for reference only.

Densities are depth-normalized with DESeq2-style median-of-ratios size factors
computed from the full gene-body count matrix (25,569 transcripts), because the
raw libraries differ in depth (total gene-body reads are 1.17x and 1.35x higher
at 30 min and 2 h than EtOH). Unnormalized results are printed afterwards as a
sensitivity check.

Per-gene sense-strand GRO-seq density (reads per bp) in two windows:
  promoter-proximal  TSS +20 .. +250
  gene body          TSS +500 .. TES
Replicates averaged into EtOH (SRR3923617/18), R1881 30 min (19/20),
R1881 2 h (21/22) - the three curves in the figure.

Run with the system python3 (numpy + scipy in the user site-packages).
"""
import csv, os, sys
import numpy as np
from scipy import stats

GRO = os.path.expanduser('~/Documents/Enrichment_AR_H3K27Ac/GRO-seq')
OUT = sys.argv[1] if len(sys.argv) > 1 else '.'
SUF = '' if os.environ.get('GRO_RAW', '') != '1' else '_RAW'

COND = {'EtOH': ['SRR3923617_perbp', 'SRR3923618_perbp'],
        'R1881 30 min': ['SRR3923619_perbp', 'SRR3923620_perbp'],
        'R1881 2 h': ['SRR3923621_perbp', 'SRR3923622_perbp']}
CL = list(COND)
SETS = [('A(I)', 'AR_activated_6h'), ('R(I)', 'AR_repressed_6h'),
        ('A(II)', 'AR_activated_24h'), ('R(II)', 'AR_repressed_24h')]
PAIRS = [('R(I)', 'A(I)'), ('R(II)', 'A(II)')]
STRANDS = [('+', 'plus strand'), ('-', 'minus strand'), ('both', 'both strands pooled')]
WINDOWS = [('prom', 'Promoter-proximal window (TSS +20 to +250 bp)'),
           ('body', 'Gene body (TSS +500 bp to TES)')]
PC = 1e-4   # pseudocount for log2 ratios: one read per 10 kb


SRR = ['SRR3923617', 'SRR3923618', 'SRR3923619', 'SRR3923620',
       'SRR3923621', 'SRR3923622']


def size_factors():
    """DESeq2 median-of-ratios size factors from the gene-body count matrix."""
    M = []
    with open(f'{GRO}/gro_body/body_counts_merged.tsv') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            M.append([int(row[c]) for c in SRR])
    M = np.array(M, float)
    lg = np.log(M[np.all(M > 0, axis=1)])
    return np.exp(np.median(lg - lg.mean(axis=1, keepdims=True), axis=0))


SF = size_factors()
NORM = {c: SF[i] for i, c in enumerate(SRR)}


def load_table(path, normalize):
    d = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            key = (row['chr'], int(row['start']), int(row['end']), row['strand'])
            d[key] = {c + '_perbp': float(row[c + '_perbp']) /
                      (NORM[c] if normalize else 1.0) for c in SRR}
    return d


NORMALIZED = os.environ.get('GRO_RAW', '') != '1'
body = load_table(f'{GRO}/gro_body/body_perbp.tsv', NORMALIZED)
prom = load_table(f'{GRO}/gro_promoter_20_250/prom_20_250_prom_perbp.tsv',
                  NORMALIZED)


def gene_set(base, strand):
    """Genes behind the Fig. 8E/F metaplot BEDs (longest transcript, +/-50 kb)."""
    out, seen, dropped = [], set(), []
    with open(f'{GRO}/{base}_genes_50kb_longest_transcript.tsv') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            c, s0, e = row['chr'], int(row['start']) - 1, int(row['end'])
            st, g = row['strand'], row['gene']
            if strand != 'both' and st != strand:
                continue
            if (c, s0, e, st) in seen:
                continue
            seen.add((c, s0, e, st))
            if st == '+':
                bk, pk = (c, s0 + 500, e, st), (c, s0 + 20, s0 + 251, st)
            else:
                bk, pk = (c, s0, e - 500, st), (c, e - 251, e - 20, st)
            if bk in body and pk in prom:
                out.append((g, st, bk, pk))
            else:
                dropped.append(g)
    if dropped:
        print(f'# {base} ({strand}): {len(dropped)} of {len(seen)} genes without a '
              f'quantified window, dropped', file=sys.stderr)
    return out


def matrix(genes, table, key_i):
    """genes x conditions array of replicate-averaged density."""
    m = np.empty((len(genes), len(CL)))
    for i, rec in enumerate(genes):
        row = table[rec[key_i]]
        for j, c in enumerate(CL):
            m[i, j] = np.mean([row[r] for r in COND[c]])
    return m


data = {}
for strand, _ in STRANDS:
    for label, base in SETS:
        g = gene_set(base, strand)
        data[strand, label] = {'genes': [(x[0], x[1]) for x in g],
                               'body': matrix(g, body, 2),
                               'prom': matrix(g, prom, 3)}

lines = []
W = lines.append
W('GRO-seq, VCaP, GSE84432. Densities are '
  + ('DEPTH-NORMALIZED with median-of-ratios size factors:'
     if NORMALIZED else 'RAW (not depth-normalized). Size factors, unapplied:'))
W('    ' + '  '.join(f'{c[-2:]} {SF[i]:.3f}' for i, c in enumerate(SRR))
  + '   (SRR39236xx; divide the density by the factor)')
pvals = []          # (window, strand, kind, label, p) for the BH pass


def stars(p):
    return ('****' if p < 1e-4 else '***' if p < 1e-3 else
            '**' if p < 1e-2 else '*' if p < 0.05 else 'ns')


# ---------------------------------------------------------------------------
# Primary result: the 16 tests shown on the figure.
# One row per plotted curve pair - 8 region sets (4 gene sets x 2 strands) x
# 2 comparisons (R1881 30 min vs EtOH, R1881 2 h vs EtOH).
# Benjamini-Hochberg across exactly these 16.
# ---------------------------------------------------------------------------
BEDS = [('A(I)', '+', 'AI_50kb_plus_genes.bed.txt'),
        ('A(I)', '-', 'AI_50kb_minus_genes.bed.txt'),
        ('R(I)', '+', 'RI_50kb_plus_genes.bed.txt'),
        ('R(I)', '-', 'RI_50kb_minus_genes.bed.txt'),
        ('A(II)', '+', 'AII_50kb_plus_genes.bed.txt'),
        ('A(II)', '-', 'AII_50kb_minus_genes.bed.txt'),
        ('R(II)', '+', 'RII_50kb_plus_genes.bed.txt'),
        ('R(II)', '-', 'RII_50kb_minus_genes.bed.txt')]
PANEL = {('A(I)', '+'): 'E, plus', ('R(I)', '+'): 'E, plus',
         ('A(I)', '-'): 'E, minus', ('R(I)', '-'): 'E, minus',
         ('A(II)', '+'): 'F, plus', ('R(II)', '+'): 'F, plus',
         ('A(II)', '-'): 'F, minus', ('R(II)', '-'): 'F, minus'}

primary = {}
for win, wname in WINDOWS:
    rows = []
    for label, strand, bed in BEDS:
        m = data[strand, label][win]
        for j, c in zip(range(1, len(CL)), CL[1:]):
            fc = np.log2((m[:, j] + PC) / (m[:, 0] + PC))
            d = m[:, j] - m[:, 0]
            n = m.shape[0]
            up, dn = int(np.sum(d > 0)), int(np.sum(d < 0))
            p = (stats.wilcoxon(m[:, j], m[:, 0], alternative='two-sided',
                                zero_method='wilcox')[1]
                 if np.any(d) else 1.0)
            rows.append([PANEL[label, strand], label, strand, bed, n, c,
                         np.median(m[:, 0]), np.median(m[:, j]),
                         np.median(fc), 2**np.median(fc),
                         up, dn, n - up - dn, 100*up/n, 100*dn/n, p])
    q = stats.false_discovery_control([r[15] for r in rows], method='bh')
    for r, qq in zip(rows, q):
        r.append(qq)
    primary[win] = rows

    W(f'\n{"#"*118}')
    W(f'# PRIMARY RESULT - {wname}')
    W(f'# 16 tests: 8 region sets (4 gene sets x 2 strands, one per BED) x '
      f'2 comparisons against EtOH.')
    W(f'# Wilcoxon matched-pairs signed rank, paired by gene, two-sided. '
      f'BH across these 16 tests.')
    W(f'# "genes up"/"genes down" count genes whose density rose/fell versus '
      f'EtOH; percentages are of n.')
    W(f'{"#"*118}\n')
    W(f'{"panel":10s} {"set":7s} {"str":4s} {"n":>5s} {"comparison":14s} '
      f'{"median EtOH":>12s} {"median trt":>11s} {"log2FC":>8s} {"ratio":>7s} '
      f'{"genes up":>12s} {"genes down":>12s} {"tied":>5s} '
      f'{"p":>11s} {"q":>10s}  sig')
    for r in rows:
        W(f'{r[0]:10s} {r[1]:7s} {r[2]:4s} {r[4]:5d} {r[5]:14s} '
          f'{r[6]:12.5f} {r[7]:11.5f} {r[8]:8.3f} {r[9]:7.2f} '
          f'{f"{r[10]} ({r[13]:.0f}%)":>12s} {f"{r[11]} ({r[14]:.0f}%)":>12s} '
          f'{r[12]:5d} {r[15]:11.3g} {r[16]:10.3g}  {stars(r[16])}')
    ns = [r for r in rows if r[16] >= 0.05]
    W(f'\n{16 - len(ns)} of 16 tests reach q < 0.05. '
      + ('All 16 reach q < 0.05.' if not ns else
         'Not significant after BH: '
         + '; '.join(f'{r[1]} {r[2]} {r[5]} (p = {r[15]:.3g}, q = {r[16]:.3g})'
                     for r in ns)))

with open(f'{OUT}/GROseq_Fig8EF_16tests{SUF}.tsv', 'w') as fh:
    fh.write('window\tpanel\tgene_set\tstrand\tbed\tn\tcomparison\t'
             'median_EtOH\tmedian_treated\tmedian_log2FC\tmedian_ratio\t'
             'genes_up\tgenes_down\tgenes_tied\tpct_up\tpct_down\t'
             'p_wilcoxon\tq_BH16\n')
    for win, _ in WINDOWS:
        for r in primary[win]:
            fh.write(win + '\t' + '\t'.join(
                f'{v:.6g}' if isinstance(v, float) else str(v) for v in r) + '\n')

W(f'\n\n{"#"*118}')
W('# SUPPORTING ANALYSIS (not the 16 primary tests)')
W(f'{"#"*118}')


for win, wname in WINDOWS:
    W(f'\n{"#"*100}\n# {wname}\n{"#"*100}')
    for strand, sname in STRANDS:
        tag = 'reference only' if strand == 'both' else 'as plotted'
        W(f'\n{"="*100}\n{wname} - {sname} ({tag})\n{"="*100}')

        W('\nMedian density (reads per bp), replicate-averaged\n')
        W(f'{"set":8s} {"n":>5s} ' + ' '.join(f'{c:>14s}' for c in CL))
        for label, _ in SETS:
            m = data[strand, label][win]
            W(f'{label:8s} {m.shape[0]:5d} ' +
              ' '.join(f'{np.median(m[:, j]):14.5f}' for j in range(len(CL))))

        W('\nAndrogen response within each gene set '
          '(Wilcoxon matched-pairs signed rank, paired by gene, two-sided)\n')
        W(f'{"set":8s} {"n":>5s} {"comparison":22s} {"median log2FC":>14s} '
          f'{"median ratio":>13s} {"p":>12s}  sig')
        for label, _ in SETS:
            m = data[strand, label][win]
            for j, c in zip(range(1, len(CL)), CL[1:]):
                fc = np.log2((m[:, j] + PC) / (m[:, 0] + PC))
                p = (stats.wilcoxon(m[:, j], m[:, 0], alternative='two-sided',
                                    zero_method='wilcox')[1]
                     if np.any(m[:, j] - m[:, 0]) else 1.0)
                pvals.append((win, strand, 'within', f'{label} EtOH vs {c}', p))
                W(f'{label:8s} {m.shape[0]:5d} {"EtOH vs " + c:22s} '
                  f'{np.median(fc):14.3f} {2**np.median(fc):13.2f} '
                  f'{p:12.3g}  {stars(p)}')

        W('\nR versus A gene sets '
          '(Mann-Whitney U on the per-gene log2 fold change over EtOH, two-sided)\n')
        W(f'{"comparison":18s} {"timepoint":14s} {"median log2FC R":>16s} '
          f'{"median log2FC A":>16s} {"difference":>11s} {"p":>12s}  sig')
        for r, a in PAIRS:
            mr, ma = data[strand, r][win], data[strand, a][win]
            for j, c in zip(range(1, len(CL)), CL[1:]):
                fr = np.log2((mr[:, j] + PC) / (mr[:, 0] + PC))
                fa = np.log2((ma[:, j] + PC) / (ma[:, 0] + PC))
                p = stats.mannwhitneyu(fr, fa, alternative='two-sided')[1]
                pvals.append((win, strand, 'RvsA_FC', f'{r} vs {a} {c}', p))
                W(f'{r + " vs " + a:18s} {c:14s} {np.median(fr):16.3f} '
                  f'{np.median(fa):16.3f} {np.median(fr)-np.median(fa):11.3f} '
                  f'{p:12.3g}  {stars(p)}')

        W('\nR versus A absolute density within each condition '
          '(Mann-Whitney U, two-sided)\n')
        W(f'{"comparison":18s} {"condition":14s} {"median R":>12s} '
          f'{"median A":>12s} {"R/A":>7s} {"p":>12s}  sig')
        for r, a in PAIRS:
            mr, ma = data[strand, r][win], data[strand, a][win]
            for j, c in enumerate(CL):
                p = stats.mannwhitneyu(mr[:, j], ma[:, j],
                                       alternative='two-sided')[1]
                pvals.append((win, strand, 'RvsA_level', f'{r} vs {a} {c}', p))
                mR, mA = np.median(mr[:, j]), np.median(ma[:, j])
                W(f'{r + " vs " + a:18s} {c:14s} {mR:12.5f} {mA:12.5f} '
                  f'{mR/mA:7.2f} {p:12.3g}  {stars(p)}')

# BH over the strand-specific tests only (the pooled block is descriptive)
sel = [i for i, v in enumerate(pvals) if v[1] != 'both']
q = stats.false_discovery_control([pvals[i][4] for i in sel], method='bh')
W(f'\n{"="*100}\nMultiple testing\n{"="*100}\n')
W(f'Benjamini-Hochberg across the {len(sel)} strand-specific tests '
  f'(2 windows x 2 strands x 18 tests).')
sig = [(q[k], pvals[i]) for k, i in enumerate(sel) if pvals[i][4] < 0.05]
W(f'{len(sig)} of {len(sel)} tests have p < 0.05; the largest q among them is '
  f'{max(x[0] for x in sig):.3g}.')
nq = [(q[k], pvals[i]) for k, i in enumerate(sel) if q[k] >= 0.05]
W(f'{len(nq)} tests fail q < 0.05:')
for qq, v in sorted(nq):
    W(f'    {v[0]:5s} {v[1]:2s} {v[2]:11s} {v[3]:34s} p = {v[4]:.3g}  q = {qq:.3g}')

txt = '\n'.join(lines)
print(txt)
with open(f'{OUT}/GROseq_Fig8EF_stats{SUF}.txt', 'w') as fh:
    fh.write(txt + '\n')

# per-gene table for the record (one row per gene, strand kept)
with open(f'{OUT}/GROseq_Fig8EF_per_gene{SUF}.tsv', 'w') as fh:
    fh.write('set\tgene\tstrand\twindow\t' + '\t'.join(CL) + '\n')
    for label, _ in SETS:
        d = data['both', label]
        for win, _ in WINDOWS:
            for (g, st), row in zip(d['genes'], d[win]):
                fh.write(f'{label}\t{g}\t{st}\t{win}\t' +
                         '\t'.join(f'{v:.6f}' for v in row) + '\n')
