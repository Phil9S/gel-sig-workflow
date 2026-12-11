// CIN signature activities (Drews and Macintyre) for one unrounded segment table with
// CINSignatureQuantification (GAP Available Source License v1.0, non-commercial academic use).
// See bin/compute_cin_signatures.R.
process CIN_SIGNATURES {
    tag "${meta.id}:${source}"
    label 'process_single'
    container "${params.container_cinsig}"

    input:
    tuple val(meta), val(source), path(segtable, stageAs: 'input/*')

    output:
    tuple val(meta), val(source), path("${meta.id}.${source}_DREWS_CIN_signature_acts.tsv"), emit: drews
    tuple val(meta), val(source), path("${meta.id}.${source}_MAC_CIN_signature_acts.tsv"),   emit: mac
    tuple val(meta), val(source), path("${meta.id}.${source}_*_CIN_signature_obj.rds"),      emit: rds

    script:
    """
    compute_cin_signatures.R \\
        --tsv '${segtable}' \\
        --prefix '${meta.id}.${source}' \\
        --experiment '${source}' \\
        --genome ${meta.build} \\
        --autosomes_only ${params.cin_autosomes_only ? 'TRUE' : 'FALSE'}
    """

    stub:
    """
    printf 'sample\\tCX1\\tCX2\\n${meta.id}\\t0.5\\t0.5\\n' > ${meta.id}.${source}_DREWS_CIN_signature_acts.tsv
    printf 'sample\\ts1\\ts2\\n${meta.id}\\t0.5\\t0.5\\n' > ${meta.id}.${source}_MAC_CIN_signature_acts.tsv
    touch ${meta.id}.${source}_DREWS_CIN_signature_obj.rds ${meta.id}.${source}_MAC_CIN_signature_obj.rds
    """
}
