// Unrounded allele-specific and total copy number segment table for a Battenberg or ASCAT fit,
// in the swgs-absolutecn segment table layout (chromosome, start, end, segVal, sample) plus
// nMajor and nMinor. See bin/cn_segment_tables.R.
process CN_SEGMENTS_UNROUNDED {
    tag "${meta.id}:${method}"
    label 'process_single'
    container "${params.container_r}"

    input:
    // purity_ploidy: Battenberg <tumour>_purity_ploidy.txt, or [] for ASCAT
    tuple val(meta), val(method), path(segments, stageAs: 'input/*'), path(purity_ploidy, stageAs: 'pp/*')

    output:
    tuple val(meta), val(method), path("${meta.id}.${method}.segments_unrounded.tsv"), emit: segtable

    script:
    def pp = purity_ploidy ? "--purity_ploidy '${purity_ploidy}'" : ''
    """
    cn_segment_tables.R \\
        --method ${method} \\
        --sample '${meta.id}' \\
        --segments '${segments}' \\
        ${pp} \\
        --gamma ${params.battenberg_platform_gamma} \\
        --out '${meta.id}.${method}.segments_unrounded.tsv'
    """

    stub:
    """
    printf 'chromosome\\tstart\\tend\\tsegVal\\tsample\\tnMajor\\tnMinor\\n1\\t1\\t249000000\\t2.03\\t${meta.id}\\t1.02\\t1.01\\n' > ${meta.id}.${method}.segments_unrounded.tsv
    """
}
