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

## Local test (no tools needed)

`nextflow run main.nf -profile test -stub` runs the full workflow on simulated data.

## Adding modules

Each step is a module in `modules/`. The SV annotation module will connect to the output of
`FINALIZE_VCF` (the two consensus VCFs), which is marked in `main.nf`.
