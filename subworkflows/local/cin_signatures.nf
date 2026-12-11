// CIN signature activities for every unrounded copy number segment table (Battenberg, ASCAT
// and sWGS), per sample, with cohort tables per source and method in summary/.
include { CIN_SIGNATURES as CIN_SIGNATURES_RUN } from '../../modules/local/cin_signatures'

workflow CIN_SIGNATURES {

    take:
    ch_segtables    // [ meta, source (battenberg | ascat | swgs), unrounded segment table ]

    main:
    CIN_SIGNATURES_RUN(ch_segtables)

    // cin_signatures_<source>_<DREWS|MAC>.tsv: one row per sample
    CIN_SIGNATURES_RUN.out.drews
        .mix(CIN_SIGNATURES_RUN.out.mac)
        .map { _meta, source, tsv -> tuple("cin_signatures_${source}_${tsv.name.contains('_DREWS_') ? 'DREWS' : 'MAC'}.tsv", tsv) }
        .collectFile(keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: "${params.outdir}/summary")

    emit:
    drews = CIN_SIGNATURES_RUN.out.drews
    mac   = CIN_SIGNATURES_RUN.out.mac
}
