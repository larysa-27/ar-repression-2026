#!/usr/bin/env python3
"""Tables S4 and S5 - GRO-seq nascent transcription at A and R gene sets (Fig. 8E/F).

Both manuscript tables carry the gene body only, the interval Figure 8E and 8F
plot. S4 is the unnormalized analysis, matching the profiles as plotted; S5
repeats it on depth-normalized densities.

Both tables carry the gene-body and promoter-proximal windows, as the GRO-seq
promoter result is now cited in the text alongside the Pol II data. S4_body and
S5_body are gene-body-only cuts kept as alternatives, written beside this script
and copied into the manuscript folder under *_genebodyonly names.

Built from GROseq_Fig8EF_16tests_RAW.tsv and GROseq_Fig8EF_16tests.tsv.
Style matches Table S3. Rebuild both with:  python3 make_tableS4_S5.py
"""
import csv, os, shutil
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt, Emu

HERE = os.path.dirname(os.path.abspath(__file__))
DEST = '${PROJECT_ROOT}/AR_repression_10.28.2026'

HEAD = ['Panel', 'Gene set', 'Strand', 'Genes (n)', 'Comparison',
        'Median EtOH', 'Median R1881', 'Ratio', 'Genes up', 'Genes down',
        'Tied', 'p', 'q']
NUM = set(range(3, 13))
BODY = ('body', 'Gene body (TSS +500 bp to TES)')
WIN_BOTH = [('body', '(A) Gene body (TSS +500 bp to TES)'),
            ('prom', '(B) Promoter-proximal window (TSS +20 to +250 bp)')]
WIN_BODY = [BODY]

# Wording that depends on whether a table carries one window or two.
TWO_WIN = dict(
    tests='giving 16 tests per window',
    windows='Panel A quantifies the gene body, from 500 bp downstream of the '
            'transcription start site to the transcription end site. Panel B '
            'quantifies the promoter-proximal window, 20 to 250 bp downstream '
            'of the transcription start site.',
    q='across the 16 tests within each window')
ONE_WIN = dict(
    tests='giving 16 tests',
    windows='Signal is quantified over the gene body, from 500 bp downstream '
            'of the transcription start site to the transcription end site, '
            'the interval plotted in Figure 8E and 8F.',
    q='across the 16 tests')

SF = '0.894 and 1.024 for the ethanol replicates, 1.031 and 1.032 for ' \
     'R1881 30 minutes, 1.147 and 0.921 for R1881 2 hours'

TABLES = {
    'S4': dict(
        src=f'{HERE}/GROseq_Fig8EF_16tests_RAW.tsv',
        wins=WIN_BOTH, words=TWO_WIN,
        out=f'{DEST}/AR_repression_TableS4_GROseq_Fig8EF.docx',
        title='Table S4. Nascent transcription at AR-activated and '
              'AR-repressed gene sets measured by GRO-seq: raw read density',
        norm='Read densities are as plotted in Figure 8E and 8F, without '
             'normalization for sequencing depth. Total gene-body reads are '
             '1.17-fold and 1.35-fold higher at 30 minutes and 2 hours than '
             'under ethanol; most of this reflects androgen-induced '
             'transcription rather than library depth, as median-of-ratios '
             'size factors computed across all 25,569 quantified transcripts '
             'differ by only about 8% between conditions. Table S5 repeats '
             'the analysis on depth-normalized densities; every 2-hour result '
             'is unchanged in direction and significance.',
        close='At 2 hours, 98–99% of A(I) genes gained gene-body signal '
              'and 92–97% of R(I) genes lost it, against a more modest '
              '63–65% of R(II) genes. At 30 minutes the R gene sets have '
              'barely moved: R(I) is not significant on either strand, and the '
              'nominally significant increase at R(II) reflects a lean of '
              '66–68% of genes, a median change of only '
              '1.09–1.10-fold, and does not survive depth normalization '
              '(Table S5).'),
    'S5': dict(
        src=f'{HERE}/GROseq_Fig8EF_16tests.tsv',
        wins=WIN_BOTH, words=TWO_WIN,
        out=f'{DEST}/AR_repression_TableS5_GROseq_Fig8EF_normalized.docx',
        title='Table S5. Nascent transcription at AR-activated and '
              'AR-repressed gene sets measured by GRO-seq: depth-normalized '
              'read density',
        norm='Table S4 repeated on depth-normalized densities. Each library '
             'was divided by its median-of-ratios size factor, computed across '
             'all 25,569 quantified transcripts (' + SF + '), before '
             'replicates were averaged. The profiles in Figure 8E and 8F are '
             'drawn from unnormalized coverage and so correspond to Table S4.',
        close='Normalization leaves every 2-hour result unchanged in direction '
              'and significance, shifting the median ratios by about 7% '
              '(A(I) 2.07- and 2.53-fold becomes 1.93- and 2.36-fold; R(I) '
              '0.58- and 0.59-fold becomes 0.54- and 0.55-fold). It changes '
              'only the 30-minute comparisons, where the effects lie close to '
              'zero in both analyses: the small increase at R(II) is no longer '
              'significant, while R(I) is already significantly reduced. '
              'Androgen therefore raises nascent transcription at A-associated '
              'genes and lowers it at R-associated genes whether or not the '
              'libraries are depth-normalized.'),
}

TABLES['S4_body'] = dict(
    TABLES['S4'],
    out=f'{HERE}/AR_repression_TableS4_GROseq_Fig8EF_genebodyonly.docx',
    wins=WIN_BODY, words=ONE_WIN)

TABLES['S5_body'] = dict(
    TABLES['S5'],
    out=f'{HERE}/AR_repression_TableS5_GROseq_Fig8EF_normalized_genebodyonly.docx',
    wins=WIN_BODY, words=ONE_WIN,
    norm='Table S4 repeated on depth-normalized densities. Each library '
         'was divided by its median-of-ratios size factor, computed across '
         'all 25,569 quantified transcripts (' + SF + '), before '
         'replicates were averaged. The profiles in Figure 8E and 8F are '
         'drawn from unnormalized coverage and so correspond to Table S4.')


def sci(v):
    v = float(v)
    if v >= 0.001:
        return f'{v:.3g}'
    m, e = f'{v:.1e}'.split('e')
    return f'{m} × 10−{int(e[1:]):d}'


def cells(r):
    panel, strand = [x.strip() for x in r['panel'].split(',')]
    return [f'8{panel}, {strand} strand', r['gene_set'],
            '+' if r['strand'] == '+' else '−', r['n'],
            'R1881 30 min vs EtOH' if '30 min' in r['comparison']
            else 'R1881 2 h vs EtOH',
            f"{float(r['median_EtOH']):.5f}",
            f"{float(r['median_treated']):.5f}",
            f"{float(r['median_ratio']):.2f}",
            f"{r['genes_up']} ({float(r['pct_up']):.0f}%)",
            f"{r['genes_down']} ({float(r['pct_down']):.0f}%)",
            r['genes_tied'], sci(r['p_wilcoxon']), sci(r['q_BH16'])]


def build(spec):
    rows = list(csv.DictReader(open(spec['src']), delimiter='\t'))
    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = Emu(10058400), Emu(7772400)
    for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'):
        setattr(sec, m, Emu(457200))
    doc.styles['Normal'].font.name = 'Arial'
    doc.styles['Normal'].font.size = Pt(9)

    def para(text, size=9, bold=False, after=6):
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(after)
        p.paragraph_format.line_spacing = 1
        r = p.add_run(text)
        r.font.size = Pt(size)
        r.bold = bold

    para(spec['title'], size=12, bold=True)
    para('Per-gene GRO-seq signal in VCaP cells (GSE84432) at the genes plotted '
         'in Figure 8E and 8F. Each row is one of the eight region sets in the '
         'figure — the four gene sets A(I), A(II), R(I) and R(II), each '
         'split by strand, as supplied to computeMatrix — compared against '
         'ethanol (EtOH) at one of the two androgen timepoints, '
         + spec['words']['tests'] +
         '. Gene sets comprise all transcripts (longest transcript '
         'per gene) with a transcription start site within ±50 kb of an '
         'A(I), A(II), R(I) or R(II) site, irrespective of expression change; '
         'these are the same gene lists used in Figure 8D.')
    para('Signal is the sense-strand GRO-seq read density (reads per bp), '
         'counted strand-specifically so that the plus-strand sets are '
         'quantified from plus-strand reads and the minus-strand sets from '
         'minus-strand reads. Replicates were averaged into the three '
         'conditions plotted: EtOH (SRR3923617, SRR3923618), R1881 30 minutes '
         '(SRR3923619, SRR3923620) and R1881 2 hours (SRR3923621, SRR3923622). '
         + spec['words']['windows'])
    para(spec['norm'])
    para('Median EtOH and Median R1881 are the median densities across genes in '
         'the set; Ratio is the median of the per-gene ratio to EtOH, so it is '
         'not the quotient of the two medians. Genes up and Genes down count '
         'the genes whose density rose or fell relative to EtOH, with the '
         'percentage of n in parentheses; Tied counts genes with an identical '
         'value in both conditions, which are excluded from the test. Up, down '
         'and tied sum to n.')
    para('p is from a two-sided Wilcoxon matched-pairs signed rank test, paired '
         'by gene. q is the Benjamini–Hochberg adjusted p '
         + spec['words']['q'] +
         '. The test assesses whether the direction of '
         'change is consistent across genes rather than the size of the shift, '
         'so the up and down counts should be read alongside q. '
         + spec['close'])

    for win, title in spec['wins']:
        para(title, size=10, bold=True, after=4)
        t = doc.add_table(rows=1, cols=len(HEAD))
        t.style = 'Table Grid'
        t.autofit = True
        for c, h in zip(t.rows[0].cells, HEAD):
            p = c.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            r = p.add_run(h)
            r.font.size = Pt(8.5)
            r.bold = True
            c.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        for src in (r for r in rows if r['window'] == win):
            for i, (c, v) in enumerate(zip(t.add_row().cells, cells(src))):
                p = c.paragraphs[0]
                p.paragraph_format.space_after = Pt(0)
                if i in NUM:
                    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
                r = p.add_run(v)
                r.font.size = Pt(8)
        doc.add_paragraph().paragraph_format.space_after = Pt(6)

    doc.save(spec['out'])
    print('wrote', spec['out'])


for k in ('S4', 'S5', 'S4_body', 'S5_body'):
    build(TABLES[k])

# keep the manuscript folder's copies of the two-window versions in step
for k in ('S4_body', 'S5_body'):
    src = TABLES[k]['out']
    dst = os.path.join(DEST, os.path.basename(src))
    shutil.copy2(src, dst)
    print('copied', dst)
