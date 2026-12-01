// Resolve a subcohort's OncodriveFML publish-dir name: user-provided legacy
// map wins, otherwise fall back to the raw analysis_type key.
def oncodrivefmlPublishDir(meta) {
    def name = params.oncodrivefml_subcohort_names?.get(meta.analysis_type) ?: meta.analysis_type
    "${params.oncodrivefml_outdir}/${params.release_version}/${name}"
}


process MAF_TO_ONCODRIVEFML_INPUT {
    container "docker.io/rocker/tidyverse:4.4.0"
    publishDir path: { oncodrivefmlPublishDir(meta) }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(sig_maf)
    path(exclude_file)

    output:
    tuple val(meta), path("${meta.cohort_prefix}_oncodrivefml.tsv"), emit: variants

    script:
    def exclude_arg = exclude_file.name == 'NO_EXCLUDE' ? '' : "${exclude_file}"
    """
    maf2oncodrivefml.R ${sig_maf} ${meta.cohort_prefix}_oncodrivefml.tsv ${exclude_arg}
    """

    stub:
    """
    touch ${meta.cohort_prefix}_oncodrivefml.tsv
    """
}


process ONCODRIVEFML_RUN {
    // Wrapper image ships OncodriveFML 2.4.0. TODO: pin to a release tag once one includes `ps`
    // (0.2.2 lacks it, which Nextflow needs for trace/report); develop-branch-latest is mutable.
    container "gitlab-registry.internal.sanger.ac.uk/team113sanger/team113_software/oncodrivefml:develop-branch-latest"
    publishDir path: { oncodrivefmlPublishDir(meta) }, mode: params.publish_dir_mode

    input:
    tuple val(meta), path(variants_tsv)
    path(elements_bed)
    path(cadd_tabix)
    path(cadd_tabix_tbi)
    path(analysis_conf_template)
    path(bgdata_conf_template)
    val(bgdata_repo)
    val(bgdata_cache)
    val(seed)

    output:
    tuple val(meta), path("*-oncodrivefml.tsv.gz"),               emit: results
    tuple val(meta), path("*-oncodrivefml.png"),  optional: true, emit: plot
    tuple val(meta), path("*-oncodrivefml.html"), optional: true, emit: report
    tuple val(meta), path("oncodrivefml.out"),                    emit: stdout_log

    script:
    """
    sed -e "s|__CADD_TABIX__|${cadd_tabix}|" \\
        -e "s|__CORES__|${task.cpus}|" \\
        ${analysis_conf_template} > oncodrive_v2.conf

    # bgconfig reads ./bgdatav2.conf before any config under \$HOME or \$XDG_CONFIG_HOME
    sed -e "s|__BGDATA_REPO__|${bgdata_repo}|" \\
        -e "s|__BGDATA_CACHE__|${bgdata_cache}|" \\
        ${bgdata_conf_template} > bgdatav2.conf

    # Keep the bgcache pickle cache (default ~/.bgcache) out of \$HOME
    export BGCACHE_HOME=\$PWD/.bgcache

    # oncodrivefml --debug does not report where bgdata resolved the genome from.
    # A TagNotFound or PackageNotFoundError here (see oncodrivefml.out) means the genome
    # is missing from params.oncodrivefml_bgdata_dir. bgdata is offline by design, so it
    # will not be downloaded: populate the directory once, as described under
    # "OncodriveFML reference data" in docs/source/user_docs/somatic_qc_pipeline.md.
    python3 -c "import bgdata; print('bgdata genomereference:', bgdata.get_path('datasets', 'genomereference', 'hg38'))" \\
        > oncodrivefml.out 2>&1

    oncodrivefml \\
        -i ${variants_tsv} \\
        -e ${elements_bed} \\
        -c oncodrive_v2.conf \\
        -s wes \\
        -o . \\
        --seed ${seed} \\
        --debug > oncodrivefml.out 2>&1 \\
        || { status=\$?; tail -n 50 oncodrivefml.out >&2; exit \$status; }
    """

    stub:
    """
    touch ${meta.cohort_prefix}-oncodrivefml.tsv.gz
    touch ${meta.cohort_prefix}-oncodrivefml.png
    touch ${meta.cohort_prefix}-oncodrivefml.html
    touch oncodrivefml.out
    """
}
