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

# permutation enrichment (SVs re-placed at random, same size and chromosome, outside gaps and problematic regions)
N_PERM          = 200        # random placements per set (raise to 1000 for final p-values)
PERM_SEED       = 1
MIN_TERM_GENES  = 5          # test terms with at least this many genes
PROMOTER_UP     = 2000       # gene = body + promoter (as in the annotation)
REF_FAI         = Path('/oak/stanford/groups/caseyg21/reference/GRCh38_no_alt_analysis_set/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai')
GENCODE_GTF     = PIPELINE / 'resources/annotation/gencode.v48.basic.annotation.gtf.gz'
ANNOT_RESOURCES = PIPELINE / 'annot_resources_hlhs.tsv'   # for the scE2G link BEDs and the gene lists
EXCLUDE_BEDS    = [PIPELINE / 'resources/annotation/blacklist.hg38.bed.gz',
                   PIPELINE / 'resources/annotation/giab_false_dup_collapsed.hg38.bed.gz',
                   PIPELINE / 'resources/annotation/hg38_unique_to_chm13v2.bed.gz']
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

def pair(tables, title, name, colors, xlabel='HC SVs', order=None, top=None, legend_title=None, height=None,
         independent=False):
    """tables: {set name: DataFrame categories x parts}.
    independent=False: same categories in both panels (order given, or by the left panel's counts).
    independent=True: each panel shows its own top categories (term plots), so the lists can differ."""
    names = list(tables)
    tot = {k: (v.sum(axis=1) if len(v) else pd.Series(dtype=float)) for k, v in tables.items()}
    if independent:
        orders = {k: list(tot[k][tot[k] > 0].sort_values().index[-top:] if top else tot[k][tot[k] > 0].sort_values().index)
                  for k in names}
    else:
        if order is None:
            allc = tot[names[0]].add(tot[names[1]], fill_value=0)
            order = list(tot[names[0]].reindex(allc.index).fillna(0).sort_values().index)
            if top:
                order = order[-top:]
        orders = {k: order for k in names}
    if not any(orders.values()):
        print(f'{title}: nothing to plot'); return
    xmax = max([float(tot[k].reindex(orders[k]).fillna(0).max()) for k in names if orders[k]] or [1]) or 1
    nmax = max(len(o) for o in orders.values())
    h = height or max(2.4, 0.3 * nmax + 1.3)
    wl = 0.33 if independent else 0.0
    fig, axes = plt.subplots(1, 2, figsize=(17 if independent else 15, h), sharey=not independent)
    for k, ax in zip(names, axes):
        if orders[k]:
            hbars(ax, tables[k], colors, SET_N[k], orders[k], xmax, show_labels=independent or ax is axes[0])
            if independent and len(orders[k]) < nmax:
                ax.set_ylim(-0.6, nmax - 0.4)
        ax.set_title(f'{k} (n={SET_N[k]:,})')
        ax.set_xlabel(xlabel)
    used = [c for c in colors if any(c in tables[k].columns and tables[k][c].sum() > 0 for k in names)]
    axes[1].legend([plt.Rectangle((0, 0), 1, 1, color=colors[c]) for c in used], used, title=legend_title,
                   loc='upper left', bbox_to_anchor=(1.01, 1), fontsize=8)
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
    for x, lab in ((300, 'Alu ~300 bp'), (6000, 'L1 ~6 kb')):
        ax.axvline(x, color='#999', ls=':', lw=1)
        ax.text(x * 1.08, 0.97, lab, transform=ax.get_xaxis_transform(), fontsize=8, color='#555', va='top')
    ax.set_xscale('log'); ax.set_xlabel('SV size (bp)'); ax.set_title(f'{k} (n={len(d):,})'); ax.legend(fontsize=8)
axes[0].set_ylabel('SVs')
fig.suptitle('SV size distribution', y=1.02, fontsize=12)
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

# ## 3. Population allele frequency

AF_BINS, AF_LABELS = [-np.inf, 0.01, 0.05, 0.5, np.inf], ['< 1%', '1–5%', '5–50%', '≥ 50%']
for col, lab, name in (('CoLoRSdb_af', 'CoLoRSdb v1.2.0 (long reads)', '03a_af_colorsdb'),
                       ('gnomADSV_af', 'gnomAD-SV v4.1 (short reads)', '03b_af_gnomad')):
    if col not in hc:
        continue
    def af_table(d, col=col):
        b = pd.cut(d[col], AF_BINS, labels=AF_LABELS, right=False).astype(object).where(d[col].notna(), 'no match')
        return pd.crosstab(b, d.svtype)
    pair(per_set(af_table), f'Population allele frequency of the SVs: {lab}', name, TYPE_COLORS,
         order=(['no match'] + AF_LABELS)[::-1], legend_title='SV type')
fig, axes = plt.subplots(1, 2, figsize=(15, 4), sharey=True)
for (k, d), ax in zip(SETS.items(), axes):
    vc = d.n_carriers.value_counts().sort_index()
    ax.bar(vc.index, vc.values, color='#6baed6')
    ax.set_xticks(vc.index); ax.set_xlabel('carriers in the cohort'); ax.set_title(f'{k} (n={len(d):,})')
axes[0].set_ylabel('SVs')
fig.suptitle('Cohort carrier count', y=1.02, fontsize=12); fig.tight_layout(); save(fig, '03c_carriers')

# ## 4. GWAS Catalog loci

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
     f'SVs with a GWAS Catalog lead SNP within {GWAS_FLANK // 1000} kb, by EFO parent category', '04a_gwas_categories',
     TYPE_COLORS, legend_title='SV type', independent=True)
cardio = set(efo.loc[efo['Parent term'].isin(['Cardiovascular disease', 'Cardiovascular measurement']), 'EFO term'])
pair(per_set(lambda d: by_type(d.assign(_t=d.gwas_trait.map(lambda s: s & cardio)), '_t')),
     f'Cardiovascular GWAS traits within {GWAS_FLANK // 1000} kb (top {TOP_N})', '04b_gwas_cardiovascular',
     TYPE_COLORS, top=TOP_N, legend_title='SV type', independent=True)

# ## 5. OMIM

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
         '05a_omim_morbid', LOC_COLORS, legend_title=LG)
    pair(per_set(lambda d: sv_table(d, '_omim_key', 'omim_morbid_genes')),
         'OMIM phenotype mapping key of the genes hit (AnnotSV: gene overlap only)', '05b_omim_key', LOC_COLORS,
         legend_title=LG, independent=True)
    pair(per_set(lambda d: sv_table(d, '_omim_inh', 'omim_morbid_genes')),
         'Inheritance of the OMIM phenotypes of the genes hit (AnnotSV: gene overlap only)', '05c_omim_inheritance',
         LOC_COLORS, legend_title=LG, independent=True)
else:
    print('no OMIM annotation (AnnotSV not run)')

# cardiac OMIM diseases per gene from the HPO annotation files (OMIM ids and names), so enhancer-gene link
# targets count too
g2dis = pd.read_csv(fetch('https://purl.obolibrary.org/obo/hp/hpoa/genes_to_disease.txt', 'hpo_genes_to_disease.txt'),
                    sep='\t', dtype=str)
hpoa = pd.read_csv(fetch('https://purl.obolibrary.org/obo/hp/hpoa/phenotype.hpoa', 'hpo_phenotype.hpoa'),
                   sep='\t', comment='#', dtype=str, usecols=[0, 1], names=['database_id', 'disease_name'], header=None)
hpoa = hpoa[hpoa.database_id.str.startswith('OMIM:', na=False)].drop_duplicates('database_id')
omim_name = dict(zip(hpoa.database_id, hpoa.disease_name))
g2dis = g2dis[g2dis.disease_id.str.startswith('OMIM:', na=False)]
g2dis['name'] = g2dis.disease_id.map(omim_name)
g2dis = g2dis[g2dis.name.notna() & g2dis.name.str.contains(CARDIAC, case=False, regex=True)]
OMIM_CARDIAC = {g: {n if len(n) <= 60 else n[:57] + '...' for n in x}
                for g, x in g2dis.groupby('gene_symbol').name.agg(set).items()}
print(f'{len(OMIM_CARDIAC):,} genes with a cardiac OMIM disease (HPO annotations)')
pair(per_set(lambda d: gene_table(d, OMIM_CARDIAC)),
     f'Cardiac OMIM diseases of the genes hit, directly or via scE2G links (top {TOP_N})', '05d_omim_cardiac',
     LOC_COLORS, top=TOP_N, legend_title='where the SV hits the gene', independent=True)

# ## 6. GenCC

gc = pd.read_csv(fetch('https://search.thegencc.org/download/action/submissions-export-tsv', 'gencc_submissions.tsv'),
                 sep='\t', low_memory=False)
RANK = ['Definitive', 'Strong', 'Moderate', 'Supportive', 'Limited', 'Disputed Evidence', 'Refuted Evidence',
        'Animal Model Only', 'No Known Disease Relationship']
gc = gc[gc.classification_title.isin(RANK)].copy()
gc['_r'] = gc.classification_title.map(RANK.index)
heart = gc[gc.disease_title.str.contains(CARDIAC, case=False, na=False)]
pairs_ = heart[heart.classification_title.isin(['Definitive', 'Strong', 'Moderate'])] \
    .sort_values('_r').drop_duplicates(['gene_symbol', 'disease_title'])
dis_class = pairs_.groupby('disease_title').classification_title.first()
g2d = {g: {f"{d if len(d) <= 55 else d[:52] + '...'} [{dis_class[d][0]}]" for d in s}
       for g, s in pairs_.groupby('gene_symbol').disease_title.agg(set).items()}
pair(per_set(lambda d: gene_table(d, g2d)),
     f'Top cardiac GenCC diseases of the genes hit (Definitive/Strong/Moderate, top {TOP_N})', '06_gencc_diseases',
     LOC_COLORS, top=TOP_N, legend_title='where the SV hits the gene', independent=True)

# ## 7. HPO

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
for root, title, name in (('HP:0000118', 'SVs by HPO organ system of their genes', '07a_hpo_systems'),
                          ('HP:0001627', 'SVs in genes annotated to each child term of Abnormal heart morphology (HP:0001627)', '07b_hpo_heart')):
    sub = p2g[p2g.hpo_id.isin(children[root])]
    g2c = sub.groupby('gene_symbol').hpo_name.agg(set).to_dict()
    pair(per_set(lambda d: gene_table(d, g2c)), title, name, LOC_COLORS, legend_title='where the SV hits the gene',
         top=TOP_N + 10, independent=True)

# ## 8. CHD gene lists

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
    pair(per_set(list_table), 'SVs hitting CHD gene lists, by where they hit the listed genes', '08a_gene_lists',
         LOC_COLORS, order=lists[::-1], legend_title=LG)

LIST = 'CHD_panel' if 'CHD_panel' in lists else (lists[0] if lists else None)
if LIST:
    def top_genes(d):
        return _table((g, l, i) for i, gl in list_genes(d, LIST) for g, l in gl.items())
    pair(per_set(top_genes), f'Top {LIST} genes by number of SVs (top {TOP_N + 10})', '08b_top_genes', LOC_COLORS,
         top=TOP_N + 10, legend_title=LG, independent=True)

# ## 9. Enrichment by permutation
#
# Each SV is placed again at random on its chromosome, keeping its size, outside assembly gaps (± 10 kb) and the
# excluded hg38-problematic regions; this is repeated `N_PERM` times for each set. For every term (CHD gene lists,
# HPO organ systems and heart-morphology terms, cardiac GenCC and OMIM diseases with ≥ `MIN_TERM_GENES` genes),
# the observed number of SVs that hit a term gene (body + promoter, or an scE2G element linked to it) is compared
# with the random placements: fold enrichment = observed / mean expected; one-sided empirical p-values for
# enrichment and depletion; Benjamini–Hochberg FDR within each set. Random placements keep gene length into account,
# but not the preference of real SVs for repeats, so a moderate enrichment of large-gene terms is expected.

rng = np.random.default_rng(PERM_SEED)
fai = pd.read_csv(REF_FAI, sep='\t', header=None, usecols=[0, 1], names=['chrom', 'len'])
fai = fai[fai.chrom.isin(set(hc.chrom))].reset_index(drop=True)
CLEN = dict(zip(fai.chrom, fai.len))
OFF = dict(zip(fai.chrom, np.concatenate([[0], np.cumsum(fai.len.values)[:-1]])))

def merge(iv):
    """iv: array (n, 2) -> merged sorted intervals."""
    if len(iv) == 0:
        return np.zeros((0, 2), dtype=np.int64)
    iv = iv[np.argsort(iv[:, 0])]
    out = [list(iv[0])]
    for a, b in iv[1:]:
        if a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return np.array(out, dtype=np.int64)

# assembly gaps (runs of N) from the FASTA, cached
gap_file = CACHE / f'gaps.{REF_FAI.name.replace(".fai", "")}.bed'
if not gap_file.exists():
    print('finding assembly gaps in the reference FASTA (once)')
    rows, chrom, pos, start = [], None, 0, None
    with open(str(REF_FAI)[:-4]) as fh:
        for line in fh:
            if line.startswith('>'):
                if start is not None:
                    rows.append((chrom, start, pos))
                chrom, pos, start = line[1:].split()[0], 0, None
                continue
            seq = line.rstrip('\n')
            if start is None and 'N' not in seq and 'n' not in seq:
                pos += len(seq); continue
            for m in re.finditer(r'[Nn]+|[^Nn]+', seq):
                isn = m.group()[0] in 'Nn'
                if isn and start is None:
                    start = pos + m.start()
                elif not isn and start is not None:
                    rows.append((chrom, start, pos + m.start())); start = None
            pos += len(seq)
        if start is not None:
            rows.append((chrom, start, pos))
    pd.DataFrame(rows).to_csv(gap_file, sep='\t', header=False, index=False)
gaps = pd.read_csv(gap_file, sep='\t', header=None, names=['chrom', 's', 'e']) if gap_file.stat().st_size else \
    pd.DataFrame(columns=['chrom', 's', 'e'])
gaps['s'] = (gaps.s - 10_000).clip(lower=0); gaps['e'] = gaps.e + 10_000
excl = [gaps]
for b in EXCLUDE_BEDS:
    if Path(b).exists():
        excl.append(pd.read_csv(b, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 's', 'e'], comment='#'))
    else:
        print(f'exclusion BED not found, skipped: {b}')
excl = pd.concat(excl)
ALLOWED = {}                                          # chrom -> (starts, ends) of allowed intervals
for c, L in CLEN.items():
    x = merge(excl.loc[excl.chrom == c, ['s', 'e']].to_numpy(np.int64).clip(0, L))
    edges = np.concatenate([[0], x.ravel(), [L]]).reshape(-1, 2)
    edges = edges[edges[:, 1] > edges[:, 0]]
    ALLOWED[c] = (edges[:, 0], edges[:, 1])
print(f'allowed sequence: {sum((e - s).sum() for s, e in ALLOWED.values()) / 1e9:.2f} Gb of {sum(CLEN.values()) / 1e9:.2f} Gb')

# genes (body + promoter) and scE2G elements, by gene symbol
gtf_rows = []
import gzip
with gzip.open(GENCODE_GTF, 'rt') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        f = line.split('\t', 9)
        if f[2] != 'gene' or f[0] not in CLEN:
            continue
        gt = re.search(r'gene_type "([^"]+)"', f[8]); gn = re.search(r'gene_name "([^"]+)"', f[8])
        if gt and gn and gt.group(1) in ('protein_coding', 'lncRNA'):
            s0, e0 = int(f[3]) - 1, int(f[4])
            s0, e0 = (s0 - PROMOTER_UP, e0) if f[6] == '+' else (s0, e0 + PROMOTER_UP)
            gtf_rows.append((gn.group(1), f[0], max(0, s0), e0))
genes_iv = pd.DataFrame(gtf_rows, columns=['gene', 'chrom', 's', 'e'])
genes_iv['ls'] = genes_iv.chrom.map(OFF) + genes_iv.s; genes_iv['le'] = genes_iv.chrom.map(OFF) + genes_iv.e
link_iv = pd.DataFrame(columns=['gene', 'ls', 'le'])
res_tab = pd.read_csv(ANNOT_RESOURCES, sep='\t', comment='#') if Path(ANNOT_RESOURCES).exists() else pd.DataFrame()
if USE_LINKS and len(res_tab):
    parts = []
    for path in res_tab.loc[res_tab.kind == 'link', 'path']:
        path = Path(path) if Path(path).is_absolute() else PIPELINE / path
        l = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2, 3], names=['chrom', 's', 'e', 'gene'],
                        comment='#', low_memory=False)
        l = l[pd.to_numeric(l.s, errors='coerce').notna() & l.chrom.isin(CLEN)]
        parts.append(pd.DataFrame({'gene': l.gene.astype(str), 'ls': l.chrom.map(OFF) + l.s.astype(np.int64),
                                   'le': l.chrom.map(OFF) + l.e.astype(np.int64)}))
    if parts:
        link_iv = pd.concat(parts)
print(f'{genes_iv.gene.nunique():,} genes; {len(link_iv):,} enhancer-gene link elements')

# terms -> gene sets
TERMS = {}
if len(res_tab):
    for n, path in res_tab.loc[res_tab.kind == 'gene_list', ['name', 'path']].itertuples(index=False):
        path = Path(path) if Path(path).is_absolute() else PIPELINE / path
        TERMS[('Gene list', n)] = set(open(path).read().split())
for root, src in (('HP:0000118', 'HPO system'), ('HP:0001627', 'HPO heart morphology')):
    sub = p2g[p2g.hpo_id.isin(children[root])]
    for t, gs in sub.groupby('hpo_name').gene_symbol.agg(set).items():
        TERMS[(src, t)] = gs
for src, g2c in (('GenCC cardiac', g2d), ('OMIM cardiac', OMIM_CARDIAC)):
    inv = defaultdict(set)
    for g, cs in g2c.items():
        for c in cs:
            inv[c].add(g)
    for t, gs in inv.items():
        TERMS[(src, t)] = gs
TERMS = {k: v for k, v in TERMS.items() if len(v) >= MIN_TERM_GENES}
gi = genes_iv.groupby('gene'); li = link_iv.groupby('gene') if len(link_iv) else None
TERM_IV = {}
for k, gs in TERMS.items():
    parts = [gi.get_group(g)[['ls', 'le']].to_numpy(np.int64) for g in gs if g in gi.groups]
    if li is not None:
        parts += [li.get_group(g)[['ls', 'le']].to_numpy(np.int64) for g in gs if g in li.groups]
    if parts:
        m = merge(np.concatenate(parts)); TERM_IV[k] = (m[:, 0], m[:, 1])
print(f'{len(TERM_IV)} terms with >= {MIN_TERM_GENES} genes: ' +
      ', '.join(f'{s} {n}' for s, n in Counter(k[0] for k in TERM_IV).items()))

def sv_linear(d):
    s0 = d.chrom.map(OFF).to_numpy(np.int64) + d.pos.to_numpy(np.int64) - 1
    e0 = d.chrom.map(OFF).to_numpy(np.int64) + np.where(d.svtype == 'INS', d.pos, d.end).astype(np.int64)
    return s0, np.maximum(e0, s0 + 1)

def counts(S, E):
    out = {}
    for k, (ts, te) in TERM_IV.items():
        idx = np.searchsorted(te, S, 'right')
        ok = idx < len(ts)
        out[k] = int((ok & (ts[np.minimum(idx, len(ts) - 1)] < E)).sum())
    return out

def shuffle(d):
    """random start for each SV on its chromosome, inside one allowed interval, same length."""
    S = np.empty(len(d), dtype=np.int64); L = (sv_linear(d)[1] - sv_linear(d)[0])
    for c, idx in d.groupby('chrom', observed=True).indices.items():
        a, b = ALLOWED[c]; cum = np.cumsum(b - a); tot = cum[-1]
        ln = L[idx]; st = np.zeros(len(idx), dtype=np.int64); todo = np.arange(len(idx))
        for _ in range(30):
            r = rng.integers(0, tot, len(todo)); k = np.searchsorted(cum, r, 'right')
            pos = a[k] + r - np.concatenate([[0], cum])[k]
            ok = pos + ln[todo] <= b[k]
            st[todo[ok]] = pos[ok]; todo = todo[~ok]
            if not len(todo):
                break
        st[todo] = a[np.argmax(b - a)]                 # very long SVs: start of the longest allowed interval
        S[idx] = st + OFF[c]
    return S, S + L

ENR = []
for k, d in SETS.items():
    d = d[d.chrom.isin(CLEN)]
    obs = counts(*sv_linear(d))
    perm = defaultdict(list)
    for it in range(N_PERM):
        for t, v in counts(*shuffle(d)).items():
            perm[t].append(v)
    for t, o in obs.items():
        x = np.array(perm[t])
        ENR.append({'set': k, 'source': t[0], 'term': t[1], 'n_genes': len(TERMS[t]), 'observed': o,
                    'expected': x.mean(), 'fold': o / x.mean() if x.mean() > 0 else np.nan,
                    'p_enrich': (1 + (x >= o).sum()) / (N_PERM + 1), 'p_deplete': (1 + (x <= o).sum()) / (N_PERM + 1)})
    print(f'{k}: {N_PERM} placements done')
ENR = pd.DataFrame(ENR)
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty_like(q); out[o] = np.minimum(q, 1); return out
ENR['fdr_enrich'] = ENR.groupby('set').p_enrich.transform(bh)
ENR['fdr_deplete'] = ENR.groupby('set').p_deplete.transform(bh)
ENR.sort_values(['set', 'p_enrich', 'fold'], ascending=[True, True, False]) \
   .to_csv(OUTDIR / f'{COHORT}.term_enrichment_permutation.tsv', sep='\t', index=False)
display(ENR.sort_values('p_enrich').groupby('set').head(10)[['set', 'source', 'term', 'n_genes', 'observed', 'expected',
                                                            'fold', 'p_enrich', 'fdr_enrich']].round(3))

# plot: per set, the top terms by enrichment p-value (each set its own list); bars = log2 fold
SRC_COLORS = {'Gene list': '#08519c', 'HPO system': '#6a51a3', 'HPO heart morphology': '#9e9ac8',
              'GenCC cardiac': '#d94801', 'OMIM cardiac': '#fd8d3c'}
top_n = TOP_N + 5
n_rows = int(ENR.groupby('set').size().clip(upper=top_n).max()) if len(ENR) else 1
fig, axes = plt.subplots(1, 2, figsize=(17, max(3, 0.3 * n_rows + 1.5)))
for (k, _), ax in zip(SETS.items(), axes):
    t = ENR[ENR.set == k].sort_values(['p_enrich', 'fold'], ascending=[True, False]).head(top_n).iloc[::-1]
    y = np.arange(len(t)); lf = np.log2(t.fold.clip(lower=1e-3))
    ax.barh(y, lf, color=[SRC_COLORS.get(s, '#999') for s in t.source], height=0.7)
    for yi, (v, q, o, e) in enumerate(zip(lf, t.fdr_enrich, t.observed, t.expected)):
        star = '***' if q < 0.01 else '**' if q < 0.05 else '*' if q < 0.1 else ''
        ax.text(v if v > 0 else 0, yi, f' {o}/{e:.0f} {star}', va='center', fontsize=7)
    ax.set_yticks(y); ax.set_yticklabels([f'{tt if len(tt) <= 55 else tt[:52] + "..."}' for tt in t.term], fontsize=7.5)
    ax.axvline(0, color='#333', lw=0.8); ax.set_xlabel('log2 fold enrichment (observed / expected)')
    ax.set_title(f'{k} (n={SET_N[k]:,})')
axes[1].legend([plt.Rectangle((0, 0), 1, 1, color=v) for v in SRC_COLORS.values()], list(SRC_COLORS), title="term source",
               loc='upper left', bbox_to_anchor=(1.01, 1), fontsize=8)
fig.suptitle(f'Term enrichment vs {N_PERM} random placements (top {top_n} by p; labels: observed/expected, '
             f'* FDR<0.1, ** <0.05, *** <0.01)', fontsize=11)
fig.tight_layout(); save(fig, '09_enrichment')

# ## 10. Context: the CHM13 allele flag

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
fig.tight_layout(); save(fig, '10a_chm13_allele')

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
    save(fig, '10b_chain_vs_pseudo')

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
