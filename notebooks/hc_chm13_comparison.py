#!/usr/bin/env python3
# Generated from hc_chm13_comparison.ipynb: same cells, runnable on a login node.

# # HC SVs with and without the T2T-CHM13 reference allele
#
# Every figure is drawn twice, side by side: **left**, all high-confidence (HC) SVs after the region filters;
# **right**, the same set without the SVs that carry the T2T-CHM13 reference allele (hg38 minor allele or error).
# All figures also go to one PDF.
#
# Runs on a login node: `python3 notebooks/hc_chm13_comparison.py` (single thread, no downloads if the cache
# `resources/annotation/notebook_cache` is filled; see `explore_annotation.ipynb` for the wget commands).

# ---- settings ----------------------------------------------------------------------------------
from pathlib import Path

PIPELINE = Path('/oak/stanford/groups/caseyg21/ruperez/longread_sv')
RESULTS  = PIPELINE / 'results_HLHS'
COHORT   = 'HLHS'
CACHE    = PIPELINE / 'resources/annotation/notebook_cache'

# base set: HC SVs after these region filters
PROBLEM_FRAC_MAX   = 0.5     # drop SVs with >= this fraction in hg38-problematic regions
DROP_ANY_BLACKLIST = True    # also drop SVs touching the ENCODE blacklist at all
# which SVs count as carrying the CHM13 reference allele (removed in the right-hand panels)
CHM13_FLAG = 'chain'         # 'chain' (CHM13_ref), 'pseudo' (pseudo-reads: chm13_has_alt) or 'either'

USE_LINKS  = True            # gene-based sections: also assign enhancer-gene link targets
GWAS_FLANK = 10_000          # bp around each SV for the GWAS overlap
TOP_N      = 20              # bars in the 'top' plots
OUTDIR     = RESULTS / 'annotation/hc_chm13_comparison'

import io, json, os, re, sys, urllib.request, zipfile
os.environ.setdefault('OMP_NUM_THREADS', '1')
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
import matplotlib
if 'ipykernel' not in sys.modules:
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
try:
    display
except NameError:                                     # running as a script
    def display(x):
        print(x.to_string() if hasattr(x, 'to_string') else x)

plt.rcParams.update({'figure.dpi': 110, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlesize': 10.5, 'axes.labelsize': 9.5, 'legend.frameon': False,
                     'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5})
TYPE_ORDER  = ['DEL', 'INS', 'DUP', 'INV', 'BND']
TYPE_COLORS = {'DEL': '#d6604d', 'INS': '#4393c3', 'DUP': '#5aae61', 'INV': '#9970ab', 'BND': '#878787'}
HOW_COLORS  = {'direct': '#2166ac', 'via links only': '#92c5de'}
# where an SV hits a gene, most severe first (one location per SV and category in the stacked bars)
LOC_COLORS  = {'whole gene': '#67001f', 'coding exon': '#d6604d', 'UTR / ncRNA exon': '#f4a582',
               'promoter': '#fddbc7', 'intron': '#4393c3', 'scE2G link only': '#b2abd2'}
LOC_RANK    = {k: i for i, k in enumerate(LOC_COLORS)}
CARDIAC = (r'heart|cardi|aort|septal|ventric|atri(?:al|um)|valv|tetralogy|fallot|truncus|transposition|'
           r'coarct|noonan|alagille|holt-oram|digeorge|velocardiofacial|char syndrome|heterotaxy|outflow')
OUTDIR.mkdir(parents=True, exist_ok=True)
PDF = PdfPages(OUTDIR / f'{COHORT}.hc_chm13_comparison.pdf')
SHOW = 'ipykernel' in sys.modules

def save(fig, name):
    fig.savefig(OUTDIR / f'{name}.png', bbox_inches='tight', dpi=150)
    PDF.savefig(fig, bbox_inches='tight')
    if SHOW:
        plt.show()
    plt.close(fig)

def fetch(url, name):
    p = CACHE / name
    if not p.exists() or p.stat().st_size == 0:
        print(f'downloading {url}')
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=600) as r, open(p, 'wb') as o:
            o.write(r.read())
    return p

def split_set(v, sep=','):
    return set(x.strip() for x in str(v).split(sep) if x.strip() and x.strip() != 'nan') if isinstance(v, str) else set()

# ---- paired plotting helpers -------------------------------------------------------------------
def hbars(ax, t, colors, n_total, order, xmax, show_labels=True):
    """Horizontal stacked bars of table t (rows = categories, columns = stack parts) on ax."""
    t = t.reindex(order).fillna(0)
    cols = [c for c in colors if c in t.columns and t[c].sum() > 0]
    left = np.zeros(len(t))
    y = np.arange(len(t))
    for c in cols:
        ax.barh(y, t[c].values, left=left, color=colors[c], label=c, height=0.7)
        left += t[c].values
    for yi, v in zip(y, left):
        ax.text(v, yi, f' {int(v):,} ({100 * v / max(n_total, 1):.1f}%)', va='center', fontsize=7)
    ax.set_yticks(y)
    if show_labels:
        ax.set_yticklabels([str(o) for o in order])
    else:
        ax.tick_params(axis='y', labelleft=False)
    ax.set_xlim(0, xmax * 1.28)
    return cols

def pair(tables, title, name, colors, xlabel='HC SVs', order=None, top=None, legend_title=None, height=None):
    """tables: {set name: DataFrame categories x parts}. Same categories in both panels, ordered by the left one."""
    names = list(tables)
    tot = {k: v.sum(axis=1) for k, v in tables.items()}
    if order is None:
        allc = tot[names[0]].add(tot[names[1]], fill_value=0)
        order = list(tot[names[0]].reindex(allc.index).fillna(0).sort_values().index)
        if top:
            order = order[-top:]
    if not order:
        print(f'{title}: nothing to plot'); return
    xmax = max(float(tot[k].reindex(order).fillna(0).max()) for k in names) or 1
    h = height or max(2.4, 0.3 * len(order) + 1.3)
    fig, axes = plt.subplots(1, 2, figsize=(15, h), sharey=True)
    for k, ax in zip(names, axes):
        cols = hbars(ax, tables[k], colors, SET_N[k], order, xmax, show_labels=(ax is axes[0]))
        ax.set_title(f'{k} (n={SET_N[k]:,})')
        ax.set_xlabel(xlabel)
    handles = [plt.Rectangle((0, 0), 1, 1, color=colors[c]) for c in colors if any(
        c in tables[k].columns and tables[k][c].sum() > 0 for k in names)]
    labels = [c for c in colors if any(c in tables[k].columns and tables[k][c].sum() > 0 for k in names)]
    axes[1].legend(handles, labels, title=legend_title, loc='upper left', bbox_to_anchor=(1.01, 1), fontsize=8)
    fig.suptitle(title, fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / h))
    save(fig, name)

def by_type(df, col):
    """Explode a set/list-valued column, count SVs per (value, svtype)."""
    e = df[['svtype', col]].copy()
    e[col] = e[col].map(lambda s: sorted(s) if isinstance(s, (set, list, tuple)) else ([s] if pd.notna(s) else []))
    e = e.explode(col).dropna(subset=[col])
    if e.empty:
        return pd.DataFrame()
    return e.groupby([col, 'svtype'], observed=True).size().unstack(fill_value=0)

def per_set(fn):
    return {k: fn(d) for k, d in SETS.items()}

# ## Load, filter and define the two sets

annot_dir = RESULTS / 'annotation'
sv = pd.read_csv(annot_dir / f'{COHORT}.sv_annotation.tsv.gz', sep='\t', low_memory=False)
sp = annot_dir / 'tables/annot_summary.json'
summ = json.load(open(sp)) if sp.exists() else {}
for c in ['hc'] + [c for c in sv.columns if c.endswith('_ref')]:
    sv[c] = sv[c].astype(str).isin(['True', 'true', '1'])

steps = [('HC (>= 2 callers)', sv.hc)]
keep = sv.hc.copy()
if 'hg38_problem_frac' in sv:
    keep &= ~(sv.hg38_problem_frac.fillna(0) >= PROBLEM_FRAC_MAX)
    steps.append((f'hg38-problematic fraction < {PROBLEM_FRAC_MAX}', keep.copy()))
if DROP_ANY_BLACKLIST and 'Blacklist_n' in sv:
    keep &= sv.Blacklist_n.fillna(0) == 0
    steps.append(('no blacklist overlap', keep.copy()))
hc = sv[keep].copy().reset_index(drop=True)
hc['svtype'] = pd.Categorical(hc.svtype, [t for t in TYPE_ORDER if t in set(hc.svtype)] +
                              sorted(set(hc.svtype) - set(TYPE_ORDER)))

chain = hc['CHM13_ref'] if 'CHM13_ref' in hc else pd.Series(False, index=hc.index)
pseudo = (hc['CHM13_pseudo_category'].fillna('') == 'chm13_has_alt') if 'CHM13_pseudo_category' in hc \
    else pd.Series(False, index=hc.index)
flag = {'chain': chain, 'pseudo': pseudo, 'either': chain | pseudo}[CHM13_FLAG]
hc['chm13_allele'] = flag.values
FLAG_LABEL = {'chain': 'CHM13_ref (T2T chain)', 'pseudo': 'pseudo-reads: chm13_has_alt',
              'either': 'CHM13_ref or pseudo-reads'}[CHM13_FLAG]
SETS = {'All HC SVs': hc, 'HC SVs without the CHM13 allele': hc[~hc.chm13_allele]}
SET_N = {k: len(v) for k, v in SETS.items()}
filt = pd.DataFrame([(s, int(m.sum())) for s, m in steps] +
                    [(f'without the CHM13 allele ({FLAG_LABEL})', SET_N['HC SVs without the CHM13 allele'])],
                    columns=['filter (cumulative)', 'SVs'])
display(filt)
bytype = pd.DataFrame({k: v.svtype.value_counts() for k, v in SETS.items()}).reindex(
    [t for t in TYPE_ORDER if t in set(hc.svtype)]).fillna(0).astype(int)
bytype['% removed'] = (100 * (1 - bytype.iloc[:, 1] / bytype.iloc[:, 0].clip(lower=1))).round(1)
display(bytype)

# cover page
fig = plt.figure(figsize=(11, 8.5))
fig.text(0.06, 0.92, f'{COHORT}: HC SVs with and without the T2T-CHM13 reference allele', fontsize=16, weight='bold')
lines = ['Left panels: all HC SVs after the region filters.  Right panels: the same set without the SVs that carry',
         f'the T2T-CHM13 reference allele ({FLAG_LABEL}).', '',
         'Region filters: ' + f'hg38-problematic fraction < {PROBLEM_FRAC_MAX}' +
         ('; no ENCODE blacklist overlap' if DROP_ANY_BLACKLIST else ''), '', 'Filters (cumulative):']
lines += [f'    {s}: {n:,}' for s, n in filt.itertuples(index=False)]
lines += ['', 'By SV type:'] + ['    ' + l for l in bytype.to_string().splitlines()]
fig.text(0.06, 0.86, '\n'.join(lines), fontsize=10, va='top', family='monospace')
save(fig, '00_cover')

# genes per SV: gene body or promoter; optionally targets of enhancer-gene links
link_names = summ.get('links') or [c[:-6] for c in hc.columns if c.endswith('_genes') and c not in ('genes',)]
link_names = [n for n in link_names if f'{n}_genes' in hc]
hc['g_direct'] = [split_set(a) | split_set(b) for a, b in zip(hc.get('genes', pd.Series('', index=hc.index)),
                                                              hc.get('genes_promoter', pd.Series('', index=hc.index)))]
hc['g_links'] = [set().union(*[split_set(v) for v in vals]) if link_names else set()
                 for vals in zip(*[hc[f'{n}_genes'] for n in link_names])] if link_names else [set()] * len(hc)
hc['g_links'] = [l - d for l, d in zip(hc.g_links, hc.g_direct)]
SETS = {'All HC SVs': hc, 'HC SVs without the CHM13 allele': hc[~hc.chm13_allele]}

def gene_locations(r):
    """gene -> where this SV hits it: whole gene > coding exon > UTR/ncRNA exon > promoter > intron > scE2G link only."""
    loc = {}
    def put(gs, l):
        for g in gs:
            if g not in loc or LOC_RANK[l] < LOC_RANK[loc[g]]:
                loc[g] = l
    body = split_set(r.get('genes'))
    put(body, 'UTR / ncRNA exon' if r.get('region') in ('utr5', 'utr3', 'ncRNA_exon') else 'intron')
    put(split_set(r.get('genes_promoter')) - body, 'promoter')
    put(split_set(r.get('genes_cds')), 'coding exon')
    put(split_set(r.get('genes_whole')), 'whole gene')
    if USE_LINKS:
        put(r['g_links'] - set(loc), 'scE2G link only')
    return loc
hc['g_loc'] = [gene_locations(r) for r in hc[[c for c in ('genes', 'genes_promoter', 'genes_cds', 'genes_whole', 'region')
                                              if c in hc] + ['g_links']].to_dict('records')]
SETS = {'All HC SVs': hc, 'HC SVs without the CHM13 allele': hc[~hc.chm13_allele]}

def _table(pairs):
    """pairs: iterable of (category, location, sv index) -> categories x locations, one (best) location per SV."""
    x = pd.DataFrame(pairs, columns=['cat', 'loc', 'i'])
    if x.empty:
        return pd.DataFrame(columns=list(LOC_COLORS))
    x['r'] = x['loc'].map(LOC_RANK)
    x = x.sort_values('r').drop_duplicates(['cat', 'i'])
    return x.groupby(['cat', 'loc']).size().unstack(fill_value=0)

def gene_table(d, gene2cats):
    """categories x gene location: SVs with >= 1 gene of the category, at the most severe location among them."""
    return _table((c, l, i) for i, loc in zip(d.index, d.g_loc) for g, l in loc.items() for c in gene2cats.get(g, ()))

def sv_table(d, cats_col, genes):
    """per-SV categories (cats_col) located at the most severe location among the SV's genes in `genes` (column)."""
    rows = []
    for i, cats, loc, gs in zip(d.index, d[cats_col], d.g_loc, d[genes]):
        ls = [loc[g] for g in split_set(gs) if g in loc] or ['intron']
        best = min(ls, key=LOC_RANK.get)
        rows += [(c, best, i) for c in cats]
    return _table(rows)
print('link sets:', ', '.join(link_names) or 'none')

# ## 1. SV size

fig, axes = plt.subplots(1, 2, figsize=(15, 4.2), sharey=True)
bins = np.logspace(np.log10(50), np.log10(max(hc['size'].max(), 1e5)), 60)
for (k, d), ax in zip(SETS.items(), axes):
    for t in [t for t in TYPE_ORDER if (d.svtype == t).any()]:
        s = d.loc[d.svtype == t, 'size'].clip(lower=50)
        ax.hist(s, bins=bins, histtype='step', lw=1.5, color=TYPE_COLORS[t], label=f'{t} (n={len(s):,})')
    for x in (300, 6000):
        ax.axvline(x, color='#999', ls=':', lw=1)
    ax.set_xscale('log'); ax.set_xlabel('SV size (bp)'); ax.set_title(f'{k} (n={len(d):,})'); ax.legend(fontsize=8)
axes[0].set_ylabel('SVs')
fig.suptitle('SV size distribution (dotted: Alu ~300 bp, L1 ~6 kb)', y=1.02, fontsize=12)
fig.tight_layout(); save(fig, '01_size')

# ## 2. Genomic region and cCREs

REGION_LABELS = {'coding_exon': 'Coding exon', 'utr5': "5' UTR", 'utr3': "3' UTR", 'ncRNA_exon': 'ncRNA exon',
                 'promoter': 'Promoter', 'intron': 'Intron', 'intergenic': 'Intergenic'}
order = [REGION_LABELS[r] for r in REGION_LABELS][::-1]
pair(per_set(lambda d: by_type(d.assign(_r=d.region.map(REGION_LABELS)), '_r')),
     'SVs by genomic region (most severe GENCODE category)', '02a_region', TYPE_COLORS, order=order,
     legend_title='SV type')

def cre_sets(d):
    out = {}
    if 'ccre_classes' in d:
        cl = d.ccre_classes.map(split_set)
        out.update({f'ENCODE {c}': cl.map(lambda s, c=c: c in s) for c in sorted(set().union(*hc.ccre_classes.map(split_set)))})
        out['ENCODE any cCRE'] = d.ccre_n.fillna(0) > 0
    for n in summ.get('extra_regions', []):
        if f'{n}_n' in d:
            out[n] = d[f'{n}_n'].fillna(0) > 0
    return pd.DataFrame({k: d.loc[m, 'svtype'].value_counts() for k, m in out.items()}).T.fillna(0) if out else pd.DataFrame()
pair(per_set(cre_sets), 'SVs overlapping cCREs (>= 1 bp; classes are not exclusive)', '02b_ccre', TYPE_COLORS,
     legend_title='SV type')

# ## 3. GWAS Catalog loci

gz = fetch('https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip',
           'gwas_associations_ontology.zip')
with zipfile.ZipFile(gz) as z:
    member = [m for m in z.namelist() if m.endswith('.tsv')][0]
    gw = pd.read_csv(z.open(member), sep='\t', low_memory=False,
                     usecols=lambda c: c in {'CHR_ID', 'CHR_POS', 'MAPPED_TRAIT', 'MAPPED_TRAIT_URI'})
gw = gw[pd.to_numeric(gw.CHR_POS, errors='coerce').notna()].copy()
gw['chrom'] = 'chr' + gw.CHR_ID.astype(str); gw['pos'] = gw.CHR_POS.astype(int)
efo = pd.read_csv(fetch('https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-efo-trait-mappings.tsv',
                        'gwas_efo_trait_mappings.tsv'), sep='\t')
uri2parent = efo.groupby('EFO URI')['Parent term'].agg(set).to_dict()
gw['parents'] = [set().union(*[uri2parent.get(u.strip(), set()) for u in str(us).split(',')]) for us in gw.MAPPED_TRAIT_URI]
gw['traits'] = gw.MAPPED_TRAIT.map(split_set)
par, trs = [set() for _ in range(len(hc))], [set() for _ in range(len(hc))]
qs = hc.pos.values - GWAS_FLANK
qe = np.where(hc.svtype == 'INS', hc.pos, hc.end) + GWAS_FLANK
for c, g in gw.groupby('chrom'):
    g = g.sort_values('pos'); pos = g.pos.values; P = g.parents.values; T = g.traits.values
    for i in np.where((hc.chrom == c).values)[0]:
        a, b = np.searchsorted(pos, qs[i], 'left'), np.searchsorted(pos, qe[i], 'right')
        if b > a:
            par[i] = set().union(*P[a:b]); trs[i] = set().union(*T[a:b])
hc['gwas_parent'], hc['gwas_trait'] = par, trs
SETS = {'All HC SVs': hc, 'HC SVs without the CHM13 allele': hc[~hc.chm13_allele]}
del gw
pair(per_set(lambda d: by_type(d, 'gwas_parent')),
     f'SVs with a GWAS Catalog lead SNP within {GWAS_FLANK // 1000} kb, by EFO parent category', '03a_gwas_categories',
     TYPE_COLORS, legend_title='SV type')
cardio = set(efo.loc[efo['Parent term'].isin(['Cardiovascular disease', 'Cardiovascular measurement']), 'EFO term'])
pair(per_set(lambda d: by_type(d.assign(_t=d.gwas_trait.map(lambda s: s & cardio)), '_t')),
     f'Cardiovascular GWAS traits within {GWAS_FLANK // 1000} kb (top {TOP_N})', '03b_gwas_cardiovascular',
     TYPE_COLORS, top=TOP_N, legend_title='SV type')

# ## 4. OMIM (AnnotSV)

if 'omim_morbid_genes' in hc:
    ph = hc.omim_phenotype.fillna('')
    INH = {'AD': 'Autosomal dominant', 'AR': 'Autosomal recessive', 'XLD': 'X-linked dominant',
           'XLR': 'X-linked recessive', 'XL': 'X-linked', 'YL': 'Y-linked', 'Mi': 'Mitochondrial',
           'Mu': 'Multifactorial', 'SMo': 'Somatic mosaicism', 'SMu': 'Somatic mutation',
           'DD': 'Digenic dominant', 'DR': 'Digenic recessive', 'IC': 'Isolated cases'}
    KEY = {'1': '(1) association', '2': '(2) linkage', '3': '(3) molecular basis known', '4': '(4) contiguous gene syndrome'}
    hc['_omim_any'] = hc.omim_morbid_genes.map(lambda v: {'OMIM morbid gene' if split_set(v) else 'no OMIM morbid gene'})
    hc['_omim_key'] = ph.map(lambda s: {KEY[k] for k in re.findall(r'\((\d)\)', s) if k in KEY})
    hc['_omim_inh'] = ph.map(lambda s: {INH[x] for e in s.split('; ') for x in re.split(r'[,\s]+', e.split(')')[-1]) if x in INH})
    pat = re.compile(r'^(.*?),?\s*(\d{6})?\s*\((\d)\)\s*(.*)$')
    def cardiac_ph(s):
        out = set()
        for e in str(s).split('; '):
            m = pat.match(e.strip()); name = (m.group(1) if m else e).strip(' ,{}[]?')
            if name and re.search(CARDIAC, name, re.I):
                out.add(name if len(name) <= 60 else name[:57] + '...')
        return out
    hc['_omim_card'] = ph.map(cardiac_ph)
    hc['_omim_any'] = hc.omim_morbid_genes.map(lambda v: {'OMIM morbid gene'} if split_set(v) else set())
    SETS = {'All HC SVs': hc, 'HC SVs without the CHM13 allele': hc[~hc.chm13_allele]}
    LG = 'where the SV hits the gene'
    pair(per_set(lambda d: sv_table(d, '_omim_any', 'omim_morbid_genes')), 'SVs overlapping OMIM morbid genes',
         '04a_omim_morbid', LOC_COLORS, legend_title=LG)
    pair(per_set(lambda d: sv_table(d, '_omim_key', 'omim_morbid_genes')),
         'OMIM phenotype mapping key of the genes hit', '04b_omim_key', LOC_COLORS, legend_title=LG)
    pair(per_set(lambda d: sv_table(d, '_omim_inh', 'omim_morbid_genes')),
         'Inheritance of the OMIM phenotypes of the genes hit', '04c_omim_inheritance', LOC_COLORS, legend_title=LG)
    pair(per_set(lambda d: sv_table(d, '_omim_card', 'omim_morbid_genes')),
         f'Cardiac OMIM phenotypes of the genes hit (top {TOP_N})', '04d_omim_cardiac', LOC_COLORS, top=TOP_N,
         legend_title=LG)
else:
    print('no OMIM annotation (AnnotSV not run)')

# ## 5. GenCC

gc = pd.read_csv(fetch('https://search.thegencc.org/download/action/submissions-export-tsv', 'gencc_submissions.tsv'),
                 sep='\t', low_memory=False)
RANK = ['Definitive', 'Strong', 'Moderate', 'Supportive', 'Limited', 'Disputed Evidence', 'Refuted Evidence',
        'Animal Model Only', 'No Known Disease Relationship']
gc = gc[gc.classification_title.isin(RANK)].copy()
gc['_r'] = gc.classification_title.map(RANK.index)
best = gc.sort_values('_r').drop_duplicates('gene_symbol').set_index('gene_symbol').classification_title
pair(per_set(lambda d: gene_table(d, {g: {c} for g, c in best.items()})),
     'SVs by the strongest GenCC classification of their genes', '05a_gencc', LOC_COLORS, order=RANK[::-1],
     legend_title='where the SV hits the gene')
heart = gc[gc.disease_title.str.contains(CARDIAC, case=False, na=False)]
hbest = heart.sort_values('_r').drop_duplicates('gene_symbol').set_index('gene_symbol').classification_title
pair(per_set(lambda d: gene_table(d, {g: {c} for g, c in hbest.items()})),
     'SVs in genes with a cardiac GenCC disease, by strongest classification', '05b_gencc_cardiac', LOC_COLORS,
     order=RANK[::-1], legend_title='where the SV hits the gene')
pairs_ = heart[heart.classification_title.isin(['Definitive', 'Strong', 'Moderate'])] \
    .sort_values('_r').drop_duplicates(['gene_symbol', 'disease_title'])
dis_class = pairs_.groupby('disease_title').classification_title.first()
g2d = {g: {f"{d if len(d) <= 55 else d[:52] + '...'} [{dis_class[d][0]}]" for d in s}
       for g, s in pairs_.groupby('gene_symbol').disease_title.agg(set).items()}
pair(per_set(lambda d: gene_table(d, g2d)),
     f'Top cardiac GenCC diseases of the genes hit (Definitive/Strong/Moderate, top {TOP_N})', '05c_gencc_diseases',
     LOC_COLORS, top=TOP_N, legend_title='where the SV hits the gene')

# ## 6. HPO

p2g = pd.read_csv(fetch('https://purl.obolibrary.org/obo/hp/hpoa/phenotype_to_genes.txt', 'hpo_phenotype_to_genes.txt'),
                  sep='\t', comment='#', header=0, names=['hpo_id', 'hpo_name', 'ncbi_gene_id', 'gene_symbol', 'disease_id'],
                  usecols=[0, 1, 2, 3, 4], dtype=str)
obo = fetch('https://purl.obolibrary.org/obo/hp.obo', 'hp.obo').read_text()
children, names = defaultdict(set), {}
for block in obo.split('[Term]')[1:]:
    tid = re.search(r'^id: (HP:\d+)', block, re.M)
    if not tid or 'is_obsolete: true' in block:
        continue
    tid = tid.group(1); names[tid] = re.search(r'^name: (.+)$', block, re.M).group(1)
    for p in re.findall(r'^is_a: (HP:\d+)', block, re.M):
        children[p].add(tid)
for root, title, name in (('HP:0000118', 'SVs by HPO organ system of their genes', '06a_hpo_systems'),
                          ('HP:0001627', 'SVs in genes annotated to abnormal heart morphology (HPO children)', '06b_hpo_heart')):
    sub = p2g[p2g.hpo_id.isin(children[root])]
    g2c = sub.groupby('gene_symbol').hpo_name.agg(set).to_dict()
    pair(per_set(lambda d: gene_table(d, g2c)), title, name, LOC_COLORS, legend_title='where the SV hits the gene')
del p2g

# ## 7. CHD genes and regions

lists = summ.get('gene_lists') or [c[:-4] for c in hc.columns if c.endswith('_hit')]
lists = [n for n in lists if f'{n}_hit' in hc]
def list_genes(d, n):
    """per SV: genes of list n hit directly (located as usual) and only via links."""
    out = []
    for i, loc, h, l in zip(d.index, d.g_loc, d[f'{n}_hit'], d.get(f'{n}_via_links', pd.Series('', index=d.index))):
        dd = split_set(h)
        out.append((i, {g: loc.get(g, 'intron') for g in dd} | {g: 'scE2G link only' for g in split_set(l) - dd}))
    return out
def list_table(d):
    return _table((n, l, i) for n in lists for i, gl in list_genes(d, n) for l in gl.values())
LG = 'where the SV hits the gene'
if lists:
    pair(per_set(list_table), 'SVs hitting CHD gene lists, by where they hit the listed genes', '07a_gene_lists',
         LOC_COLORS, order=lists[::-1], legend_title=LG)

LIST = 'CHD_panel' if 'CHD_panel' in lists else (lists[0] if lists else None)
if LIST:
    def top_genes(d):
        return _table((g, l, i) for i, gl in list_genes(d, LIST) for g, l in gl.items())
    pair(per_set(top_genes), f'Top {LIST} genes by number of SVs (top {TOP_N + 10})', '07b_top_genes', LOC_COLORS,
         top=TOP_N + 10, legend_title=LG)

p = fetch('https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv', 'clingen_regions_GRCh38.tsv')
lines = [l for l in p.read_text().splitlines() if l and (not l.startswith('#') or l.startswith('#ISCA'))]
cg = pd.read_csv(io.StringIO('\n'.join(lines)), sep='\t')
cg.columns = [c.lstrip('#').strip() for c in cg.columns]
loc = cg['Genomic Location'].str.extract(r'(chr[\dXY]+):\s*(\d+)-(\d+)')
cg['chrom'], cg['s'], cg['e'] = loc[0], pd.to_numeric(loc[1]), pd.to_numeric(loc[2])
hi = pd.to_numeric(cg['Haploinsufficiency Score'], errors='coerce'); ts = pd.to_numeric(cg['Triplosensitivity Score'], errors='coerce')
cg = cg[cg.chrom.notna() & ((hi >= 2) | (ts >= 2))]
hc_end = np.where(hc.svtype == 'INS', hc.pos, hc.end)
reg = [set() for _ in range(len(hc))]
for name, c_, s_, e_ in zip(cg['ISCA Region Name'], cg.chrom, cg.s, cg.e):
    for i in np.where((hc.chrom == c_).values & (hc.pos.values <= e_) & (hc_end >= s_))[0]:
        reg[i].add(name)
hc['_clingen'] = reg
SETS = {'All HC SVs': hc, 'HC SVs without the CHM13 allele': hc[~hc.chm13_allele]}
pair(per_set(lambda d: by_type(d, '_clingen')), 'SVs in ClinGen dosage-sensitive regions (HI or TS score >= 2)',
     '07c_clingen', TYPE_COLORS, legend_title='SV type')

# ## 8. Context: the CHM13 allele flag

# % with the CHM13 allele by SV type (all consensus / HC / base set) and by carriers, coloured by CoLoRSdb AF
FREQ = 'CoLoRSdb_af' if 'CoLoRSdb_af' in hc else None
sets3 = {'All consensus': sv, 'HC': sv[sv.hc], 'HC after region filters': sv[keep]}
def flag_of(d):
    c = d['CHM13_ref'] if 'CHM13_ref' in d else pd.Series(False, index=d.index)
    p = (d['CHM13_pseudo_category'].fillna('') == 'chm13_has_alt') if 'CHM13_pseudo_category' in d else c & False
    return {'chain': c, 'pseudo': p, 'either': c | p}[CHM13_FLAG]
types = [t for t in TYPE_ORDER if (sv.svtype == t).any() and t != 'BND']
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(15, 4.8))
w, xs = 0.8 / 3, np.arange(len(types) + 1)
for k, ((name, d), color) in enumerate(zip(sets3.items(), ['#bdbdbd', '#6baed6', '#08519c'])):
    f = flag_of(d)
    v = [100 * f[d.svtype == t].mean() if (d.svtype == t).any() else 0 for t in types] + [100 * f.mean()]
    b = ax.bar(xs + (k - 1) * w, v, w, color=color, label=name)
    ax.bar_label(b, labels=[f'{x:.0f}' for x in v], fontsize=7, padding=1)
ax.set_xticks(xs); ax.set_xticklabels(types + ['All']); ax.legend(fontsize=8)
ax.set_ylabel(f'% with the CHM13 allele ({FLAG_LABEL})'); ax.set_title('SVs carrying the T2T-CHM13 reference allele')
d = hc
n_by = d.groupby('n_carriers').size()
if FREQ:
    BINS, LABELS = [-np.inf, 0.01, 0.05, 0.5, np.inf], ['< 1%', '1–5%', '5–50%', '≥ 50%']
    ORDER = ['no match'] + LABELS
    COLORS = dict(zip(ORDER, ['#d9d9d9', '#fee8c8', '#fdbb84', '#e34a33', '#7f0000']))
    af = pd.cut(d[FREQ], BINS, labels=LABELS, right=False).astype(object).where(d[FREQ].notna(), 'no match')
    st = pd.crosstab(d.n_carriers, af.where(d.chm13_allele)).reindex(columns=ORDER, fill_value=0).div(n_by, axis=0) * 100
    bottom = np.zeros(len(st))
    for b_ in ORDER:
        ax2.bar(st.index, st[b_], bottom=bottom, color=COLORS[b_], label=b_, width=0.8); bottom += st[b_].values
    ax2.legend(title='CoLoRSdb AF', fontsize=8, title_fontsize=8, loc='upper left')
else:
    bottom = (100 * d.groupby('n_carriers').chm13_allele.mean()).values
    ax2.bar(n_by.index, bottom, color='#08519c')
for c, tot in zip(n_by.index, bottom):
    ax2.text(c, tot + 1, f'n={n_by[c]:,}', ha='center', va='bottom', fontsize=6, rotation=90)
ax2.set_xticks(n_by.index); ax2.set_xlabel('carriers in the cohort'); ax2.set_ylabel('% with the CHM13 allele')
ax2.set_ylim(0, 105); ax2.set_title('HC SVs after region filters: CHM13 allele by number of carriers')
fig.tight_layout(); save(fig, '08a_chm13_allele')

if 'CHM13_pseudo_category' in hc and 'CHM13_ref' in hc:
    CATS = ['chm13_has_alt', 'chm13_diff_allele', 'both_supported', 'novel_vs_both', 'maps_elsewhere', 'unresolved']
    LAB = {'chm13_has_alt': 'CHM13 has the SV allele', 'chm13_diff_allele': 'CHM13 has a different-length allele',
           'both_supported': 'Both alleles in CHM13', 'novel_vs_both': 'Novel vs hg38 and CHM13',
           'maps_elsewhere': 'Maps elsewhere', 'unresolved': 'Unresolved'}
    COL = dict(zip([LAB[c] for c in CATS], ['#08519c', '#6baed6', '#9e9ac8', '#41ab5d', '#fdae6b', '#d9d9d9']))
    e = hc[hc.CHM13_pseudo_category.fillna('') != ''].copy()
    tr = pd.to_numeric(e.get('TandemRepeats_frac', 0), errors='coerce').fillna(0) >= 0.5
    rows = {}
    for f_, fn in ((True, 'CHM13_ref'), (False, 'not CHM13_ref')):
        for t_, tn in ((False, 'outside tandem repeats'), (True, 'in tandem repeats')):
            g = e[(e.CHM13_ref == f_) & (tr == t_)]
            rows[f'{fn} · {tn} (n={len(g):,})'] = g.CHM13_pseudo_category.map(LAB).value_counts(normalize=True) * 100
    tab = pd.DataFrame(rows).T.reindex(columns=list(COL)).fillna(0)
    fig, ax = plt.subplots(figsize=(13, 3.4))
    left = np.zeros(len(tab))
    for c in COL:
        ax.barh(range(len(tab)), tab[c], left=left, color=COL[c], label=c, height=0.65)
        for y, (l, v) in enumerate(zip(left, tab[c])):
            if v >= 5:
                ax.text(l + v / 2, y, f'{v:.0f}%', ha='center', va='center', fontsize=8,
                        color='white' if c in (LAB['chm13_has_alt'], LAB['novel_vs_both']) else '#222')
        left += tab[c].values
    ax.set_yticks(range(len(tab))); ax.set_yticklabels(tab.index); ax.invert_yaxis(); ax.set_xlim(0, 100)
    ax.set_xlabel('% of HC SVs'); ax.set_title('Pseudo-read category of HC SVs flagged / not flagged by the chain annotation')
    ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1), fontsize=8)
    save(fig, '08b_chain_vs_pseudo')

# ## Export

PDF.close()
out = hc.drop(columns=[c for c in hc.columns if c.startswith('_')]).copy()
for c in ['g_direct', 'g_links', 'gwas_parent', 'gwas_trait']:
    if c in out:
        out[c] = out[c].map(lambda s: ','.join(sorted(s)))
out.to_csv(OUTDIR / f'{COHORT}.hc_filtered.with_chm13_allele.tsv.gz', sep='\t', index=False)
out[~out.chm13_allele].to_csv(OUTDIR / f'{COHORT}.hc_filtered.without_chm13_allele.tsv.gz', sep='\t', index=False)
print(f"PDF: {OUTDIR / f'{COHORT}.hc_chm13_comparison.pdf'}")
print(f"tables: {COHORT}.hc_filtered.with_chm13_allele.tsv.gz ({len(out):,}), "
      f"{COHORT}.hc_filtered.without_chm13_allele.tsv.gz ({int((~out.chm13_allele).sum()):,}) in {OUTDIR}")
