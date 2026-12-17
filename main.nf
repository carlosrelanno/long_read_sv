nextflow.enable.dsl = 2

/*
 * Long-read SV calling: joint genotyping and consensus across callers (PacBio HiFi)
 * ========================================================================
 *  samples.tsv (sample_id, bam, sex[, type])
 *    -> alignment with pbmm2 of samples given as unaligned HiFi BAMs (one or more per sample)
 *    -> per-sample QC (mosdepth, samtools stats)
 *    -> per-sample SV evidence, stored once and reused in later runs (storeDir):
 *         sawfish discover dir, pbsv .svsig.gz, Sniffles2 .snf
 *    -> joint genotyping of all samples per caller
 *    -> consensus_joint_sv     : SVs merged across callers, with SUPP = number of callers
 *    -> hc_consensus_joint_sv  : SVs found by >= params.hc_min_callers callers
 *    -> HTML report
 *
 * Adding samples later: append rows to samples.tsv and rerun with -resume. Per-sample steps of
 * samples already processed are skipped (their outputs exist in params.store_dir); only the new
 * samples are processed, and the joint steps are redone with all samples.
 */

include { PREP_GAPS; ANNOTSV; ANNOTATE_SV; COMPRESS_ANNOTATED; ANNOT_REPORT } from './modules/annotate'
include { PBMM2_INDEX; ALIGN_PBMM2 }                from './modules/align'
include { MOSDEPTH; SAMTOOLS_STATS }                 from './modules/qc'
include { SAWFISH_DISCOVER; SAWFISH_JOINT_CALL }     from './modules/sawfish'
include { PBSV_DISCOVER; PBSV_JOINT_CALL }           from './modules/pbsv'
include { SNIFFLES_SNF; SNIFFLES_JOINT_CALL }        from './modules/sniffles'
include { MAKE_REGIONS; NORMALIZE_VCF }              from './modules/normalize'
include { CONSENSUS_PREP; TRUVARI_COLLAPSE; CONSENSUS_BUILD; FINALIZE_VCF } from './modules/consensus'
include { REPORT }                                   from './modules/report'

// ---------------------------------------------------------------------------
// Sample sheet
// ---------------------------------------------------------------------------
// Each row is one BAM. A sample is either
//   aligned:   one aligned, indexed BAM (.bai/.csi next to it), or
//   unaligned: one or more unaligned HiFi BAMs (e.g. one per SMRT Cell), aligned here with pbmm2.
// The optional 'type' column (aligned/unaligned) sets it explicitly; otherwise a BAM with a
// .bai/.csi index is taken as aligned and one without it as unaligned.
// Returns [sample_id, type, [bams], index_or_null, sex]
def readSamples(String path) {
    def f = file(path, checkIfExists: true)
    def lines = f.readLines().findAll { it.trim() && !it.startsWith('#') }
    def header = lines[0].split('\t')*.trim()
    ['sample_id', 'bam'].each { col ->
        if (!(col in header)) error "samples.tsv: missing column '${col}' (found: ${header})"
    }
    def rows = lines.drop(1).collect { l ->
        def v = l.split('\t', -1)*.trim()
        def r = [:]
        header.eachWithIndex { h, i -> r[h] = i < v.size() ? v[i] : '' }
        r
    }
    def bySample = new LinkedHashMap()
    rows.each { r ->
        if (!(r.sample_id ==~ /[A-Za-z0-9._-]+/)) error "samples.tsv: invalid sample_id '${r.sample_id}' (use letters, digits, . _ -)"
        def bam = file(r.bam, checkIfExists: true).toAbsolutePath()
        def idx = [file("${bam}.bai"), file("${bam}.csi"), file(bam.toString().replaceAll(/\.bam$/, '.bai'))].find { it.exists() }
        def type = (r.type ?: '').toLowerCase() ?: (idx ? 'aligned' : 'unaligned')
        if (!(type in ['aligned', 'unaligned'])) error "samples.tsv: type must be 'aligned' or 'unaligned' (${r.sample_id}: '${r.type}')"
        if (type == 'aligned' && !idx) error "samples.tsv: aligned BAM without .bai/.csi index: ${bam}"
        bySample.get(r.sample_id, []) << [bam: bam, idx: idx, type: type, sex: r.sex ?: '']
    }
    bySample.collect { id, rs ->
        def types = rs*.type.unique()
        if (types.size() > 1) error "samples.tsv: sample '${id}' mixes aligned and unaligned BAMs"
        if (types[0] == 'aligned' && rs.size() > 1) error "samples.tsv: sample '${id}' has ${rs.size()} aligned BAMs (give one, or the unaligned BAMs to align them together)"
        def sex = (rs*.sex.find { it } ?: '').toUpperCase()
        if (sex in ['M', 'MALE']) sex = 'XY'
        if (sex in ['F', 'FEMALE']) sex = 'XX'
        if (!(sex in ['XX', 'XY'])) sex = ''        // empty = infer from coverage
        [id, types[0], rs*.bam, types[0] == 'aligned' ? rs[0].idx.toAbsolutePath() : null, sex]
    }
}

// Annotation resources sheet (params.annot_resources): name, kind, path
//   kind: region (BED; column 4 = label), link (BED; column 4 = target gene[, column 5 = cell type]),
//         score (BED; column 4 = score, e.g. ChromBPNet logFC[, column 5 = variant id]), gene_list (one gene per line),
//         sv_freq (population SV allele frequencies from bin/svfreq_from_vcf.py),
//         ref_diff (differences between hg38 and another assembly from bin/chain_ref_diffs.py)
// Optional path parameters: empty, 'none' or a bare --flag (true/false) mean "not given"
def optPath(v) { (v instanceof Boolean || !v || v.toString() in ['none', 'null']) ? '' : v.toString() }

def readAnnotResources(String path) {
    if (!path) return []
    def lines = file(path, checkIfExists: true).readLines().findAll { it.trim() && !it.startsWith('#') }
    def header = lines[0].split('\t')*.trim()
    if (header != ['name', 'kind', 'path']) error "annot_resources: header must be name<TAB>kind<TAB>path (found: ${header})"
    def res = lines.drop(1).collect { l ->
        def (n, k, p) = l.split('\t')*.trim()
        if (!(n ==~ /[A-Za-z0-9_]+/)) error "annot_resources: name '${n}' must be letters, digits or _"
        if (!(k in ['region', 'link', 'score', 'gene_list', 'sv_freq', 'ref_diff'])) error "annot_resources: kind must be region, link, score, gene_list, sv_freq or ref_diff (${n}: '${k}')"
        [n, k, file(p, checkIfExists: true)]
    }
    if (res*.get(0).unique().size() != res.size()) error "annot_resources: duplicated names"
    if (res*.get(2)*.name.unique().size() != res.size()) error "annot_resources: two files with the same file name; rename one"
    res
}

// Sex from mosdepth: chrY coverage relative to autosomes
def inferSex(summaryFile) {
    def auto = 0d, autoLen = 0d, y = null
    summaryFile.readLines().drop(1).each { l ->
        def f = l.split('\t')
        if (f[0] ==~ /chr\d+/) { auto += (f[2] as double); autoLen += (f[1] as double) }
        if (f[0] == 'chrY') y = (f[3] as double)
    }
    if (!autoLen || y == null) return ['XX', 'NA']
    def ratio = y / (auto / autoLen)
    return [ratio > 0.2 ? 'XY' : 'XX', String.format('%.3f', ratio)]
}

workflow {
    def callers = params.callers.tokenize(',')*.trim()
    ['sawfish', 'pbsv', 'sniffles'].with { known ->
        callers.each { if (!(it in known)) error "Unknown caller '${it}' (available: ${known})" }
    }

    def samples = readSamples(params.samplesheet)
    log.info "Samples (${samples.size()}): " + samples.collect { "${it[0]}${it[1] == 'unaligned' ? " (align ${it[2].size()} BAM)" : ''}" }.join(', ')
    log.info "Callers: ${callers.join(', ')} | per-sample store: ${params.store_dir} | reference: ${params.ref_name} (${file(params.ref).name})"
    def pre_aligned = samples.findAll { it[1] == 'aligned' }*.get(0)
    if (params.ref_name != 'GRCh38' && pre_aligned)
        log.warn "ref_name=${params.ref_name}: these samples are given as aligned BAMs and are used as they are; check that they are aligned to ${file(params.ref).name} (or set type=unaligned / give the unaligned BAMs): ${pre_aligned.join(', ')}"

    ref     = file(params.ref, checkIfExists: true)
    ref_fai = file("${params.ref}.fai", checkIfExists: true)
    trf     = file(params.trf_bed, checkIfExists: true)

    ch_samples = Channel.fromList(samples)          // [id, type, [bams], index, declared_sex]

    // --- Alignment of unaligned samples ---------------------------------------
    ch_bams = ch_samples.filter { it[1] == 'aligned' }.map { id, t, bams, idx, sex -> tuple(id, bams[0], idx) }
    if (samples.any { it[1] == 'unaligned' }) {
        PBMM2_INDEX(ref)
        ALIGN_PBMM2(ch_samples.filter { it[1] == 'unaligned' }.map { id, t, bams, idx, sex -> tuple(id, bams) },
                    PBMM2_INDEX.out)
        ch_bams = ch_bams.mix(ALIGN_PBMM2.out)
    }

    // --- QC --------------------------------------------------------------------
    MOSDEPTH(ch_bams)
    SAMTOOLS_STATS(ch_bams)

    // Sex: declared in samples.tsv, otherwise inferred from coverage
    ch_sex = MOSDEPTH.out.summary
        .join(ch_samples.map { id, t, bams, idx, sex -> tuple(id, sex) })
        .map { id, summary, declared ->
            def (inferred, ratio) = inferSex(summary)
            tuple(id, declared ?: inferred, declared ?: '', inferred, ratio)
        }
    ch_sex_table = ch_sex
        .map { id, used, declared, inferred, ratio -> "${id}\t${used}\t${declared}\t${inferred}\t${ratio}\n" }
        .collectFile(name: 'sample_sex.tsv', seed: "sample_id\tsex_used\tsex_declared\tsex_inferred\tchrY_autosome_ratio\n",
                     sort: true)

    // BAM read-group sample name -> sample_id (sawfish names samples after the BAM SM tag)
    ch_sample_map = SAMTOOLS_STATS.out.sm
        .map { id, sm -> "${sm.text.trim()}\t${id}\n" }
        .collectFile(name: 'sample_map.tsv', sort: true)

    MAKE_REGIONS(ref_fai)

    // --- SV calling ------------------------------------------------------------
    ch_raw = Channel.empty()

    if ('sawfish' in callers) {
        no_cn   = file("${projectDir}/assets/no_expected_cn")
        excl    = params.sawfish_cnv_excluded ? file(params.sawfish_cnv_excluded, checkIfExists: true) : file("${projectDir}/assets/no_cnv_excluded")
        excl_ix = params.sawfish_cnv_excluded ? file("${params.sawfish_cnv_excluded}.tbi", checkIfExists: true) : file("${projectDir}/assets/no_cnv_excluded.tbi")
        cn_xx   = params.sawfish_expected_cn_xx ? file(params.sawfish_expected_cn_xx, checkIfExists: true) : no_cn
        cn_xy   = params.sawfish_expected_cn_xy ? file(params.sawfish_expected_cn_xy, checkIfExists: true) : no_cn

        ch_sawfish_in = ch_bams
            .join(ch_sex.map { id, used, d, i, r -> tuple(id, used) })
            .map { id, bam, bai, sex -> tuple(id, bam, bai, sex == 'XY' ? cn_xy : cn_xx) }
        SAWFISH_DISCOVER(ch_sawfish_in, ref, ref_fai, excl, excl_ix)

        ch_sawfish_joint = SAWFISH_DISCOVER.out
            .join(ch_bams)
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { rows -> tuple(rows.collect { it[0] }, rows.collect { it[1] }, rows.collect { it[2].toString() }) }
        SAWFISH_JOINT_CALL(ch_sawfish_joint, ref, ref_fai)
        ch_raw = ch_raw.mix(SAWFISH_JOINT_CALL.out)
    }

    if ('pbsv' in callers) {
        PBSV_DISCOVER(ch_bams, trf)
        PBSV_JOINT_CALL(PBSV_DISCOVER.out.map { id, svsig -> svsig }.toSortedList { a, b -> a.name <=> b.name },
                        ref, ref_fai)
        ch_raw = ch_raw.mix(PBSV_JOINT_CALL.out)
    }

    if ('sniffles' in callers) {
        SNIFFLES_SNF(ch_bams, ref, ref_fai, trf)
        SNIFFLES_JOINT_CALL(SNIFFLES_SNF.out.map { id, snf -> snf }.toSortedList { a, b -> a.name <=> b.name },
                            ref, ref_fai)
        ch_raw = ch_raw.mix(SNIFFLES_JOINT_CALL.out)
    }

    NORMALIZE_VCF(ch_raw, MAKE_REGIONS.out.first(), ch_sample_map.first())

    // --- Consensus across callers ----------------------------------------------
    ch_norm = NORMALIZE_VCF.out.vcf.toSortedList { a, b -> a[0] <=> b[0] }
        .map { rows -> tuple(rows.collect { it[0] }, rows.collect { it[1] }, rows.collect { it[2] }) }
    ch_sample_ids = Channel.value(samples.collect { it[0] }.join(','))

    CONSENSUS_PREP(ch_norm, ch_sample_ids)
    TRUVARI_COLLAPSE(CONSENSUS_PREP.out.merged)
    CONSENSUS_BUILD(CONSENSUS_PREP.out.sites, TRUVARI_COLLAPSE.out, ref_fai, ch_sample_ids)
    FINALIZE_VCF(CONSENSUS_BUILD.out.vcfs.flatten().map { v -> tuple(v.baseName, v) })

    // --- Annotation ----------------------------------------------------------------
    if (params.annotate) {
        def res = readAnnotResources(optPath(params.annot_resources))
        def ccre_path = optPath(params.encode_ccre)
        def annotsv_path = optPath(params.annotsv_dir)
        def flag = [region: '--regions', link: '--links', score: '--scores', gene_list: '--gene-lists', sv_freq: '--sv-freq', ref_diff: '--ref-diffs',
                    pseudo: '--pseudo', pseudo_meta: '--pseudo-meta']
        // built-in masks: repeats and problematic regions (not counted as functional)
        def masks = [['RepeatMasker', optPath(params.rmsk_bed)], ['Blacklist', optPath(params.blacklist_bed)],
                     ['GIAB_FalseDup', optPath(params.giab_dup_bed)], ['hg38_unique', optPath(params.hg38_unique_bed)],
                     ['TandemRepeats', params.mask_trf ? optPath(params.trf_bed) : '']]
                    .findAll { it[1] }.collect { [it[0], 'mask', file(it[1], checkIfExists: true)] }
        res = res + masks
        // built-in population SV allele frequencies from long reads (CoLoRSdb)
        def colors = optPath(params.colors_svfreq)
        if (colors) res = res + [['CoLoRSdb', 'sv_freq', file(colors, checkIfExists: true)]]
        // built-in population SV allele frequencies with ancestry breakdown (gnomAD-SV v4.1, short reads)
        def gnomad = optPath(params.gnomad_svfreq)
        if (gnomad) {
            if (!file(gnomad).exists()) error "gnomad_svfreq: ${gnomad} not found; run setup_annotation.sh or set --gnomad_svfreq none"
            res = res + [['gnomADSV', 'sv_freq', file(gnomad)]]
        }
        // built-in hg38 vs T2T-CHM13 reference differences (from the T2T liftover chain)
        def chm13 = optPath(params.chm13_ref_diffs)
        if (chm13) {
            if (!file(chm13).exists()) error "chm13_ref_diffs: ${chm13} not found; run setup_annotation.sh or set --chm13_ref_diffs none"
            res = res + [['CHM13', 'ref_diff', file(chm13)]]
        }
        // optional: pseudo-read categories vs T2T-CHM13 (sv_pseudoreads.py, long_read_GRCh38_vs_CHM13), joined by VCF ID
        def pseudo = optPath(params.chm13_pseudo)
        if (pseudo) {
            def meta = pseudo.replaceAll(/\.sv_category\.tsv$/, '.meta.tsv')
            if (!file(pseudo).exists()) error "chm13_pseudo: ${pseudo} not found"
            if (meta == pseudo || !file(meta).exists()) error "chm13_pseudo: expected ${meta} next to the <label>.sv_category.tsv file"
            res = res + [['CHM13_pseudo', 'pseudo', file(pseudo)], ['CHM13_pseudo', 'pseudo_meta', file(meta)]]
        }
        if (res*.get(2)*.name.unique().size() != res.size()) error "annotation: two resource files with the same file name; rename one"
        flag.mask = '--masks'
        def res_args = res.groupBy { it[1] }.collect { k, rs -> flag[k] + ' ' + rs.collect { "${it[0]}=${it[2].name}" }.join(' ') }.join(' ')
        log.info "Annotation: GENCODE ${file(params.gencode_gtf).name}" + (ccre_path ? ", ENCODE cCREs" : "") +
                 (annotsv_path ? ", AnnotSV" : "") + (res ? ", " + res.collect { "${it[0]} (${it[1]})" }.join(', ') : "")
        log.info "Annotation arguments: ${res_args}"
        def ccre = ccre_path ? file(ccre_path, checkIfExists: true) : file("${projectDir}/assets/no_ccre")
        def ch_consensus = FINALIZE_VCF.out.filter { vcf, tbi -> vcf.name == "${params.cohort}.consensus_joint_sv.vcf.gz" }.first()
        PREP_GAPS(ref)
        ch_annotsv = annotsv_path ? ANNOTSV(ch_consensus) : Channel.value(file("${projectDir}/assets/no_annotsv"))
        ANNOTATE_SV(ch_consensus, ref_fai, file(params.gencode_gtf, checkIfExists: true), ccre, PREP_GAPS.out,
                    ch_annotsv, res.collect { it[2] }, res_args)
        COMPRESS_ANNOTATED(ANNOTATE_SV.out.vcfs.flatten().map { v -> tuple(v.baseName, v) })
        ANNOT_REPORT(ANNOTATE_SV.out.table, ANNOTATE_SV.out.tables)
    }

    // --- Report ----------------------------------------------------------------
    def run_info = groovy.json.JsonOutput.toJson([
        run_name: workflow.runName, started: workflow.start.toString(), cohort: params.cohort,
        callers: callers, samplesheet: file(params.samplesheet).toAbsolutePath().toString(),
        ref: params.ref, trf_bed: params.trf_bed, min_sv_len: params.min_sv_len, max_sv_len: params.max_sv_len,
        hc_min_callers: params.hc_min_callers, priority: params.priority,
        collapse_refdist: params.collapse_refdist, collapse_pctsize: params.collapse_pctsize,
        nextflow: workflow.nextflow.version.toString(), containers: workflow.container,
        session: workflow.sessionId.toString(), command: workflow.commandLine,
    ])
    ch_qc = MOSDEPTH.out.summary.join(MOSDEPTH.out.dist).join(SAMTOOLS_STATS.out.stats)
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { rows -> rows.collect { it[1..3] }.flatten() }

    REPORT(
        file(params.samplesheet),
        ch_qc,
        ch_sex_table,
        CONSENSUS_BUILD.out.tables,
        Channel.value(run_info)
    )
}
