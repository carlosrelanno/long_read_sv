process REPORT {
    label 'python'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path samplesheet
    path qc_files
    path sex_table
    path tables
    val run_info

    output:
    path "${params.cohort}_sv_report.html"

    script:
    """
    cat > run_info.json <<'END'
${run_info}
END
    make_report.py --samplesheet ${samplesheet} --qc-dir . --sex ${sex_table} --tables ${tables} \\
        --run-info run_info.json --out ${params.cohort}_sv_report.html
    """
}
