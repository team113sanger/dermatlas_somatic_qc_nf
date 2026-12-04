include { MAF_TO_DNDSCV_INPUT; DNDSCV_RUN } from "../modules/dndscv.nf"

workflow DNDSCV {
    take:
    sig_maf_ch          // tuple(meta, sig_maf) — one per subcohort
    refdb               // path
    covariates          // path, or sentinel file named NO_COV when not provided
    merge_by_patient    // 'y' | 'n'

    main:

    MAF_TO_DNDSCV_INPUT(sig_maf_ch, merge_by_patient)

    // Fan out across covariate modes. When a real covariates file is supplied
    // we run dndscv twice per subcohort (with & without covariates) to match
    // the legacy manual analysis layout. When the sentinel NO_COV is used we
    // only run the without_covariates mode.
    def has_cov = covariates.name != 'NO_COV'

    // dndscv aborts when a subcohort has no coding substitutions (e.g. tiny
    // subcohorts with only indels), and its selection estimates are meaningless
    // on very few samples. Count SNVs (single-base ref & alt) and distinct
    // samples (sampleID column; patients when merge_by_patient is set) in the
    // sampleID/chr/pos/ref/mut table, and skip subcohorts below either threshold.
    // Rows without a numeric position (e.g. a header) are ignored.
    // Stub runs produce empty files, so bypass the check there.
    def min_snvs    = params.dndscv_min_snvs as int
    def min_samples = params.dndscv_min_samples as int

    MAF_TO_DNDSCV_INPUT.out.mut_table
    | filter { meta, mut ->
        if (workflow.stubRun) return true
        def rows = mut.readLines()
            .collect { it.split('\t') }
            .findAll { f -> f.size() >= 5 && f[2] ==~ /\d+/ }
        def n_snv     = rows.count { f -> f[3] ==~ /[ACGT]/ && f[4] ==~ /[ACGT]/ }
        def n_samples = rows.collect { f -> f[0] }.unique().size()
        if (n_snv < min_snvs) {
            log.warn "Skipping dNdScv for ${meta.cohort_prefix}: ${n_snv} SNV(s) found (dndscv_min_snvs = ${min_snvs})"
            return false
        }
        if (n_samples < min_samples) {
            log.warn "Skipping dNdScv for ${meta.cohort_prefix}: ${n_samples} sample(s) found (dndscv_min_samples = ${min_samples})"
            return false
        }
        true
    }
    | flatMap { meta, mut ->
        def rows = [ tuple(meta + [covariate_mode: 'without_covariates'], mut, refdb, file("${projectDir}/assets/NO_COV")) ]
        if (has_cov) {
            rows << tuple(meta + [covariate_mode: 'with_covariates'], mut, refdb, covariates)
        }
        rows
    }
    | set { run_inputs }

    DNDSCV_RUN(run_inputs)

    emit:
    genes       = DNDSCV_RUN.out.genes
    stdout_log  = DNDSCV_RUN.out.stdout_log
}
