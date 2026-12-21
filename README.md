# longread_sv — Long-read SV calling with joint genotyping and caller consensus

Nextflow pipeline that calls structural variants (SVs) in PacBio HiFi long reads (Fiber-seq
included) with **sawfish**, **pbsv** and **Sniffles2**. All samples are genotyped together, and
the three callers are combined into a consensus.

## What it does

```
samples.tsv ──► [pbmm2 alignment if the BAM is unaligned] ──► per-sample QC (mosdepth, samtools stats, sex)
            ──► per-sample SV evidence (stored and reused)
                  sawfish discover · pbsv discover (.svsig.gz) · Sniffles2 (.snf)
            ──► joint genotyping of all samples, per caller
            ──► consensus across callers (truvari collapse)
                  <cohort>.consensus_joint_sv.vcf.gz      all SVs, INFO/SUPP = number of callers
                  <cohort>.hc_consensus_joint_sv.vcf.gz   SVs with SUPP ≥ hc_min_callers (2)
            ──► HTML report
            ──► SV annotation (genomic region, cCREs, AnnotSV, own resources) + annotation report
```

## Usage

1. **Resources (once):** `bash setup_resources.sh <dir>` downloads two sets of files:
   - from sawfish: the expected copy-number BEDs for each sex and the CNV-excluded regions;
   - the tandem-repeat annotation.
2. **Containers (once):** `bash check_containers.sh` fills in the samtools and mosdepth tags in
   `nextflow.config` and lists the available versions.
3. **Samples:** copy `assets/samples.template.tsv` to `samples.tsv` and fill it in
   (`sample_id`, `bam`, `sex`, and optionally `type`). Each row is one BAM:
   - **Aligned** BAM (pbmm2, GRCh38 no-alt) with a `.bai`/`.csi` next to it: used as is.
     Give one row per sample.
   - **Unaligned** BAM (HiFi BAM from the instrument, with a `.pbi` or no index): the pipeline
     aligns it with `pbmm2 align --preset HIFI --sort`. If a sample has several SMRT Cells, give
     **one row per cell with the same `sample_id`**. They are aligned together into a single BAM.
   - The type is detected from the `.bai`/`.csi` index. The `type` column (`aligned`/`unaligned`)
     overrides it.
   - BAMs aligned by the pipeline are stored in `<aligned_dir>/<sample_id>/aligned/` (inside
     `store_dir` by default) and are not aligned again.
   - Each aligned BAM takes ~50–100 GB, so check the Oak quota.
   - `--align_strip_kinetics true` (the default) removes the kinetics tags but keeps MM/ML
     (5mC, m6A).

   If `sex` is empty, it is inferred from chrY coverage.
4. **Run:** `sbatch run_pipeline.sbatch`. It accepts parameters, e.g.
   `sbatch run_pipeline.sbatch --cohort trio1 --samplesheet trio1.tsv --outdir results_trio1`.

## Comparing references (GRCh38 vs CHM13)

`bin/compare_refs.py` compares the consensus calls of two runs of the same cohort (sites by type, size and
chromosome; SVs and hom-alt genotypes per genome; sites by number of carriers). With `--annot` (annotation table of
the GRCh38 run) it also shows the GRCh38 counts without the `CHM13_ref` SVs, the count expected on CHM13 if only
those disappeared.

```
python3 bin/compare_refs.py \
  --a GRCh38=results/consensus/HLHS.hc_consensus_joint_sv.vcf.gz \
  --b CHM13=runs_chm13/results_chm13/consensus/HLHS_chm13.hc_consensus_joint_sv.vcf.gz \
  --annot results/annotation/HLHS.hc_consensus_joint_sv.sv_annotation.tsv.gz --outdir ref_comparison
```

## Adding samples

Add rows to `samples.tsv` and run again.
- Per-sample steps (alignment, QC and each caller's discovery step) are stored in
  `params.store_dir`.
- They are **not repeated** for samples already there, even if the work dir or the cohort changes.
- Only new samples are processed. Joint genotyping and the consensus are redone with all samples.
- To redo a sample, delete `<store_dir>/<sample_id>`.

By default `store_dir` is `per_sample/` inside the pipeline folder. `/scratch` is purged after
90 days, so point it to Oak or `$GROUP_HOME` (`--store_dir /path`).

## Outputs (`results/`)

| Folder | Contents |
|---|---|
| `consensus/` | `consensus_joint_sv` and `hc_consensus_joint_sv` (VCF + index) |
| `joint/<caller>/` | Joint VCF of each caller, normalised (chr1–22, X, Y; sample names from `samples.tsv`) |
| `joint_raw/<caller>/` | Original joint VCF of each caller |
| `<cohort>_sv_report.html` | Report: per-sample QC, SVs per caller and sample, consensus, parameters |
| `pipeline_info/` | Nextflow execution report, timeline and trace |

### Consensus VCF fields

- `INFO/SUPP`: number of callers that detect the SV in the cohort. `SUPP_CALLERS`: which ones.
- `INFO/REP_CALLER`: the caller whose record is reported (`params.priority` order: sawfish, pbsv, sniffles).
- `INFO/CALLER_IDS`: the original ID in each caller.
- `INFO/SVCLAIM`: sawfish evidence (J/D/DJ).
- `FORMAT/GT`: genotype from the highest-priority caller that calls the SV in that sample.
- `FORMAT/CS`: number of callers that call the SV **in that sample**.
- `FORMAT/FT`: `PASS` if CS ≥ `hc_min_callers`, otherwise `LowSupport`.
- `FORMAT/CGT`: genotype from each caller, in the order given in the header.

`hc_consensus_joint_sv` holds the SVs with SUPP ≥ 2 at cohort level. To keep only genotypes
supported by ≥2 callers in each sample, use `bcftools view -i 'FMT/FT="PASS"'`.

## Criteria

- Filters before the consensus:
  - FILTER PASS;
  - size 50 bp – 1 Mb;
  - no BND;
  - at least one sample with a non-reference genotype.
- Matching across callers:
  - same type (DUP = INS);
  - ≤500 bp apart;
  - ≥70% size similarity;
  - sequence is not compared;
  - two calls from the same caller are never merged.

  Tune it with `--collapse_refdist` and `--collapse_pctsize`.
- The other callers do not detect sawfish's depth-based CNVs (`SVCLAIM=D`), so these almost
  never reach the HC set.

## SV annotation

Runs on `consensus_joint_sv` after the consensus (turn it off with `--annotate false`).

**Setup (once):**
1. Run `bash check_containers.sh`. It also fills in the AnnotSV container tag.
2. Run `bash setup_annotation.sh` in `sh_dev` or as a job. It downloads into `resources/annotation/`:
   - GENCODE v48 basic;
   - ENCODE SCREEN v4 cCREs;
   - RepeatMasker (UCSC hg38, as BED);
   - CoLoRSdb v1.2.0 long-read SV allele frequencies;
   - gnomAD-SV v4.1 allele frequencies, global and per genetic ancestry group;
   - hg38-vs-T2T-CHM13 insertions and deletions ≥ 50 bp from the official T2T liftover chain;
   - hg38-problematic regions: ENCODE blacklists, GIAB false/collapsed duplications, and hg38 regions not aligned to T2T-CHM13 (from the GRCh38→CHM13v2.0 chain);
   - the AnnotSV human annotations (~20–30 GB).

**What each SV gets** (columns of `annotation/<cohort>.sv_annotation.tsv.gz`, and INFO fields
of `annotation/*.annotated.vcf.gz`):

| Block | Fields |
|---|---|
| Type and frequency | type, size, callers (SUPP), carriers in the cohort, cohort AF |
| Genomic region | most severe region over GENCODE Ensembl-canonical transcripts: coding exon > 5′ UTR > 3′ UTR > ncRNA exon > promoter (TSS −2 kb/+500 bp) > intron > intergenic. Also genes overlapped, genes whose CDS or promoter is hit, genes fully deleted/duplicated, and nearest protein-coding TSS |
| ENCODE cCREs | number and classes overlapped (PLS, pELS, dELS, CA-CTCF, …) |
| Repeats | RepeatMasker (label class/family) and the tandem repeats of `trf_bed`: elements overlapped, labels, fraction of the SV covered (`*_FRAC`) |
| hg38-problematic regions | same fields for: ENCODE blacklists (Boyle v2 + unified ENCFF356LFX), GIAB GRCh38 false/collapsed duplications, hg38 sequence without a 1:1 alignment to T2T-CHM13v2.0 (from the official liftover chain), and reference N-gaps ± `gap_flank` (10 kb). `HG38_PROBLEM` lists which ones the SV overlaps; such calls are often reference artefacts |
| AnnotSV | ACMG class, ranking score, OMIM morbid genes, ClinGen HI/TS, and `benign_sv_afmax` / `benign_sv_source`: highest AF among benign SVs of the same type that fully overlap the SV, from gnomAD-SV r4 (short reads), CMRI, PacBio-CoLoRS and HPRC (long reads), DGV, 1000 Genomes… These catalogues keep only common SVs, so a missing value means "no common benign SV", not frequency 0 |
| Long-read population frequency | `CoLoRSdb_af`: allele frequency of the matching SV in CoLoRSdb v1.2.0 (PacBio HiFi, pbsv + jasmine; all frequencies). Match: same type (INS/DUP interchangeable); DEL/DUP/INV ≥50% reciprocal overlap; INS within 500 bp and ≥50% size similarity. Other catalogues can be added as `sv_freq` resources (converted with `bin/svfreq_from_vcf.py`) |
| Ancestry-specific frequency | `gnomADSV_af` and `gnomADSV_af_<pop>` (afr, amr, asj, eas, fin, mid, nfe, sas, ...): frequency of the matching SV in gnomAD-SV v4.1 (63k genomes, GATK-SV on short reads), overall and in each genetic ancestry group. Same matching rules as CoLoRSdb. Short reads miss many insertions and SVs in repeats, so a missing value is common for small INSs. Any `sv_freq` resource built with `bin/svfreq_from_vcf.py` gets `<name>_af_<pop>` columns when its VCF has `AF_<pop>` or `<pop>_AF` INFO fields. `--gnomad_svfreq none` skips it |
| CHM13 reference allele | `CHM13_ref` (VCF flag `CHM13_REF`) and `CHM13_ref_match`: the SV matches an insertion or deletion of ≥ 50 bp between hg38 and T2T-CHM13v2.0 (`bin/chain_ref_diffs.py` on `grch38-chm13v2.chain`: gaps inside each chain and between consecutive chains). A DEL in the sample matches sequence present only in hg38; an INS/DUP matches sequence present only in CHM13. Same matching rules as CoLoRSdb. These samples carry the CHM13 allele: hg38 has the minor allele or an error there. Complements `hg38_unique` (a mask of hg38 regions ≥ 1 kb without a 1:1 alignment). `--chm13_ref_diffs none` skips it |
| CHM13 pseudo-reads (optional) | `CHM13_pseudo_category` (INFO `CHM13_PSEUDO`), `CHM13_pseudo_alt_in_chm13`, `CHM13_pseudo_ref_in_chm13`: category of the pseudo-read alignment of each SV to T2T-CHM13 from `sv_pseudoreads.py` ([long_read_GRCh38_vs_CHM13](https://github.com/carlosrelanno/long_read_GRCh38_vs_CHM13)): `chm13_has_alt` (the sample carries the CHM13 allele), `novel_vs_both`, `chm13_diff_allele`, `both_supported`, `maps_elsewhere`, `unresolved`. Run the pseudo-reads on `<outdir>/consensus/<cohort>.consensus_joint_sv.vcf.gz` (or the HC VCF) and pass `--chm13_pseudo <label>.sv_category.tsv` (its `<label>.meta.tsv` must sit next to it); SVs are joined by VCF ID, SVs not evaluated stay empty. The report adds the categories by SV type and the agreement with `CHM13_ref` |
| Own resources | from `--annot_resources` (see below) |

Optional: `--annot_flags true` adds the `RARE` flag (≤ `max_carriers` carriers, and benign-SV AF and CoLoRSdb AF < `rare_af`), the `CANDIDATE` flag (HC, rare and functional), and a candidate table. These are off by default.

**Own resources** (own cREs, ChromBPNet cREs and motif hits, scE2G links, CHD genes): give a TSV
with `--annot_resources`. The template is `assets/annot_resources.template.tsv`; it has the
columns `name`, `kind` and `path`.
- `region`: a BED file. Column 4 is an optional label (cell type, TF…). The output gives the
  number of elements overlapped and their labels.
- `link`: a BED file of element–gene links: gene in column 4 and, optionally, cell type in column 5
  (a header line is skipped). The output gives the target genes and cell types of the elements
  overlapped, and `gene@celltype` pairs in the table.
- `gene_list`: one gene per line. The output gives the listed genes hit, directly or through links.
  The report shows, per list, how many listed genes the HC SVs reach (gene body or linked enhancer),
  and an SV table only for the lists whose name starts with `CHD` (change with `--annot_gene_list_tables`).

**Enrichment:** the report compares the fraction of SVs in each region or feature with the same
SVs placed at random on the same chromosome, with the same size and avoiding assembly gaps
(`--n_shuffle` placements).

**Outputs:**
- `annotation/`: the annotation table, annotated VCFs, and `tables/` (enrichment, per-sample
  counts, candidates);
- `<cohort>_sv_annotation_report.html`.

To annotate an existing run without recalling, rerun the same command with `-resume`.

## Local test (no tools needed)

`nextflow run main.nf -profile test -stub` runs the full workflow on simulated data.

## Adding modules

Each step is a module in `modules/`. The SV annotation module will connect to the output of
`FINALIZE_VCF` (the two consensus VCFs), which is marked in `main.nf`.

## Exploration notebook

`notebooks/explore_annotation.ipynb` reads `<outdir>/annotation/<cohort>.sv_annotation.tsv.gz`, keeps the HC SVs,
removes those in hg38-problematic / blacklisted regions (optionally those carrying the CHM13 allele), and plots SV
sizes, genomic regions and cCREs, GWAS Catalog loci, OMIM, GenCC, HPO, CHD gene lists and ClinGen dosage-sensitive
regions. Set `PIPELINE`, `RESULTS` and `COHORT` in the first cell. It downloads GWAS Catalog, GenCC, HPO and ClinGen
files once into `resources/annotation/notebook_cache` (commands to pre-fill the cache are in the notebook) and saves
the figures to `<outdir>/annotation/notebook_figures`.

## Running on T2T-CHM13 (comparison with GRCh38)

`-profile chm13` runs the same alignment, calling and consensus on T2T-CHM13v2.0 (`chm13v2.0_maskedY_rCRS.fa`),
with its own per-sample store (`per_sample_chm13`) and output folder (`results_chm13`). Annotation is reduced to
what exists for CHM13: GENCODE v48 basic, RepeatMasker and the TRF annotation lifted with the official T2T chain
(`bin/liftover_chain.py`), CoLoRSdb v1.2.0 CHM13 and gene lists. ENCODE cCREs, AnnotSV, gnomAD-SV and the
hg38-problematic masks are off.

```bash
bash setup_chm13.sh                     # once: chain, lifted GTF/RepeatMasker/TRF, sawfish expected CN, CoLoRSdb CHM13
mkdir -p runs_chm13 && cd runs_chm13    # own folder = own -resume history (do not mix with the GRCh38 runs)
sbatch --export=ALL,LRSV_DIR=$(realpath ..) ../run_pipeline.sbatch -profile chm13 \
    --samplesheet ../samples_chm13.tsv --cohort HLHS_CHM13
```

The sample sheet must give unaligned BAMs (aligned by pbmm2 to CHM13) or BAMs already aligned to CHM13; the
pipeline warns about pre-aligned BAMs because it cannot tell which reference they use.

`notebooks/hc_chm13_comparison.ipynb` (and the same cells as `notebooks/hc_chm13_comparison.py`, runnable on a
login node with `python3 notebooks/hc_chm13_comparison.py`) draws every figure of the exploration twice, side by
side: all HC SVs after the region filters, and the same set without the SVs that carry the T2T-CHM13 reference
allele (`CHM13_FLAG`: chain, pseudo-reads or either). Gene-based bars are split by where the SV hits the genes
(whole gene, coding exon, UTR/ncRNA exon, promoter, intron, scE2G link only); term plots show each set's own top
terms. It also tests term enrichment (CHD gene lists, HPO, cardiac GenCC/OMIM diseases) against random placements
of the SVs (same size and chromosome, outside gaps and problematic regions). It writes one PDF with all figures,
the PNGs, both tables and the enrichment table to `<outdir>/annotation/hc_chm13_comparison/`.

