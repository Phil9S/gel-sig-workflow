// Battenberg clonal and subclonal copy number for a tumour/normal WGS pair.
// Reference paths in params.genomes are relative to the staged reference bundle.
// Intermediates (up to ~12 GB per sample) stay in the work directory unless
// --battenberg_cleanup deletes them or --battenberg_scratch runs the task on node-local disk.
// Shell run after a successful Battenberg: deletes every top-level file or directory that is not
// a declared output.
def battenbergCleanup(meta) {
    if (!params.battenberg_cleanup) return ''
    def t = meta.tumour_name
    def keep = [
        "${t}_copynumber.txt", "${t}_copynumber_extended.txt", "${t}_purity_ploidy.txt", "${t}_rho_and_psi.txt",
        "${t}_segment_masking_details.txt", "${t}_refit_suggestions.txt", "${t}_copynumber_solution_status.txt",
        "${t}.BAFsegmented.txt", "${t}.logRsegmented.txt", "${t}_chrX_copynumber.txt",
        '*.png', "${meta.id}.battenberg.log", "${meta.id}.battenberg.memprofile.tsv"
    ]
    if (params.battenberg_keep_fit_inputs) {
        keep += ["${t}_mutantBAF.tab", "${t}_mutantLogR.tab", "${t}_mutantLogR_gcCorrected.tab"]
    }
    keep += ['tumour', 'normal', 'battenberg_ref']
    return """
    for f in *; do
        [ -e "\$f" ] || [ -L "\$f" ] || continue
        case "\$f" in
            ${keep.join('|')}) ;;
            *) rm -rf -- "\$f" ;;
        esac
    done
    """
}

// Background memory profile (--battenberg_mem_profile): every `interval` seconds, the RSS of this
// task's processes (descendants of the task shell, so other jobs on the node are excluded),
// summed by type: R (main session and the per-chromosome workers), java (Beagle, one per phasing
// worker), alleleCounter, other. The last Battenberg log line shows the stage. Bash builtins and
// /proc only, no ps. Assumes 4 KiB pages.
def battenbergMemProfileStart(meta, interval) {
    if (!params.battenberg_mem_profile) return ''
    return """
    battenberg_mem_profile() {
        local out=\$1 log=\$2 me=\$\$ stat rest p pid ppid q comm rss total r java ac other nr nj last
        local -A parent
        printf 'time\\ttotal_mb\\tR_mb\\tjava_mb\\talleleCounter_mb\\tother_mb\\tn_R\\tn_java\\tlog\\n' > "\$out"
        while :; do
            total=0; r=0; java=0; ac=0; other=0; nr=0; nj=0
            parent=()
            for p in /proc/[0-9]*; do
                read -r stat < "\$p/stat" 2>/dev/null || continue
                rest=\${stat##*) }; read -r _ ppid _ <<< "\$rest"
                parent[\${p#/proc/}]=\$ppid
            done
            for pid in "\${!parent[@]}"; do
                # keep descendants of the task shell only
                q=\${parent[\$pid]}
                while [ "\$q" != "\$me" ] && [ "\$q" -gt 1 ]; do q=\${parent[\$q]:-0}; done
                [ "\$q" = "\$me" ] || continue
                p=/proc/\$pid
                read -r _ rss _ < "\$p/statm" 2>/dev/null || continue
                read -r comm < "\$p/comm" 2>/dev/null || continue
                rss=\$(( rss * 4096 / 1048576 ))
                case "\$comm" in
                    R)             r=\$(( r + rss )); nr=\$(( nr + 1 )) ;;
                    java)          java=\$(( java + rss )); nj=\$(( nj + 1 )) ;;
                    alleleCounter) ac=\$(( ac + rss )) ;;
                    *)             other=\$(( other + rss )) ;;
                esac
                total=\$(( total + rss ))
            done
            last=''
            [ -s "\$log" ] && last=\$(tail -n 1 "\$log" | tr '\\t' ' ' | cut -c1-100)
            printf '%s\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%s\\n' "\$(date +%FT%T)" \$total \$r \$java \$ac \$other \$nr \$nj "\$last" >> "\$out"
            sleep ${interval}
        done
    }
    battenberg_mem_profile ${meta.id}.battenberg.memprofile.tsv ${meta.id}.battenberg.log > /dev/null 2>&1 &
    MEM_PROFILE_PID=\$!
    trap 'kill \$MEM_PROFILE_PID 2>/dev/null || true' EXIT
    """
}

def battenbergMemProfileStop() {
    return params.battenberg_mem_profile ? 'kill $MEM_PROFILE_PID 2>/dev/null || true' : ''
}

process BATTENBERG {
    tag "${meta.id}"
    label 'process_high'
    container "${params.container_battenberg}"

    input:
    tuple val(meta),
          path(tumour_bam, stageAs: 'tumour/*'),
          path(tumour_bai, stageAs: 'tumour/*'),
          path(normal_bam, stageAs: 'normal/*'),
          path(normal_bai, stageAs: 'normal/*'),
          path(ref_dir,    stageAs: 'battenberg_ref')

    output:
    tuple val(meta), path("${meta.tumour_name}_copynumber.txt"),                                  emit: copynumber
    tuple val(meta), path("${meta.tumour_name}_purity_ploidy.txt"), path("${meta.tumour_name}_rho_and_psi.txt"), emit: purity_ploidy
    tuple val(meta), path("${meta.tumour_name}_copynumber_extended.txt"),                         emit: copynumber_extended
    tuple val(meta), path("*.png"),                                                               emit: plots, optional: true
    tuple val(meta), path("${meta.tumour_name}{_segment_masking_details.txt,_refit_suggestions.txt,_copynumber_solution_status.txt,.BAFsegmented.txt,.logRsegmented.txt,_chrX_copynumber.txt}"), emit: aux, optional: true
    tuple val(meta), path("${meta.tumour_name}_mutant{BAF,LogR,LogR_gcCorrected}.tab"),           emit: fit_inputs, optional: true
    tuple val(meta), path("${meta.id}.battenberg.log"),                                           emit: log
    tuple val(meta), path("${meta.id}.battenberg.memprofile.tsv"),                                emit: memprofile, optional: true

    script:
    def g = params.genomes[meta.build]
    // optional reference arguments: omitted when unset for this genome build
    def ref_args = [
        impute_info:           g.battenberg_impute_info,
        g1000_loci_prefix:     g.battenberg_g1000_loci_prefix,
        g1000_alleles_prefix:  g.battenberg_g1000_alleles_prefix,
        gc_prefix:             g.battenberg_gc_prefix,
        rt_prefix:             g.battenberg_rt_prefix,
        problem_loci:          g.battenberg_problem_loci,
        chrom_coord_file:      g.battenberg_chrom_coord_file,
        beagle_jar:            g.battenberg_beagle_jar,
        beagle_ref_template:   g.battenberg_beagle_ref_template,
        beagle_plink_template: g.battenberg_beagle_plink_template
    ].findAll { k, v -> v != null && v.toString() != '' }
     .collect { k, v -> "--${k} '${v}'" }
     .join(' ')
    // Phasing runs task.cpus chromosomes at once, each in its own R worker (~1 GB) with its own
    // Beagle JVM started with -Xms = -Xmx = beagle_max_mem; the main R session needs ~4 GB.
    // Split what is left of the allocation between the JVMs, capped at --battenberg_beagle_max_mem.
    def beagle_mem = [[params.battenberg_beagle_max_mem.toString().toInteger(),
                       (task.memory.toGiga() - 4).intdiv(task.cpus) - 1].min(), 1].max()
    def cleanup = battenbergCleanup(meta)
    """
    ${battenbergMemProfileStart(meta, 30)}
    # Battenberg/htslib expect <bam>.bai next to each BAM
    [ -e "${tumour_bam}.bai" ] || ln -s "\$(basename "${tumour_bai}")" "${tumour_bam}.bai"
    [ -e "${normal_bam}.bai" ] || ln -s "\$(basename "${normal_bai}")" "${normal_bam}.bai"

    run_battenberg.R \\
        --samplename '${meta.tumour_name}' \\
        --normalname '${meta.normal_name}' \\
        --tumour_bam '${tumour_bam}' \\
        --normal_bam '${normal_bam}' \\
        --sex '${meta.sex}' \\
        --genomebuild '${meta.build}' \\
        --ref_dir battenberg_ref \\
        ${ref_args} \\
        --use_beagle ${params.battenberg_use_beagle} \\
        --beagle_max_mem ${beagle_mem} \\
        --beagle_window ${params.battenberg_beagle_window} \\
        --beagle_overlap ${params.battenberg_beagle_overlap} \\
        --cpus ${task.cpus} \\
        --min_ploidy ${params.battenberg_min_ploidy} \\
        --max_ploidy ${params.battenberg_max_ploidy} \\
        --min_rho ${params.battenberg_min_rho} \\
        --max_rho ${params.battenberg_max_rho} \\
        --min_goodness ${params.battenberg_min_goodness} \\
        --platform_gamma ${params.battenberg_platform_gamma} \\
        --phasing_gamma ${params.battenberg_phasing_gamma} \\
        --segmentation_gamma ${params.battenberg_segmentation_gamma} \\
        --segmentation_kmin ${params.battenberg_segmentation_kmin} \\
        --phasing_kmin ${params.battenberg_phasing_kmin} \\
        --clonality_dist_metric ${params.battenberg_clonality_dist_metric} \\
        --ascat_dist_metric ${params.battenberg_ascat_dist_metric} \\
        --uninformative_baf_threshold ${params.battenberg_uninformative_baf_threshold} \\
        --min_normal_depth ${params.battenberg_min_normal_depth} \\
        --min_base_qual ${params.battenberg_min_base_qual} \\
        --min_map_qual ${params.battenberg_min_map_qual} \\
        --calc_seg_baf_option ${params.battenberg_calc_seg_baf_option} \\
        --max_allowed_state ${params.battenberg_max_allowed_state} \\
        --enhanced_grid_search ${params.battenberg_enhanced_grid_search} \\
        2>&1 | tee ${meta.id}.battenberg.log
    ${battenbergMemProfileStop()}
    ${cleanup}
    """

    stub:
    """
    ${battenbergMemProfileStart(meta, 1)}
    echo 'stub stage' > ${meta.id}.battenberg.log
    sleep 3
    ${battenbergMemProfileStop()}
    printf 'chr\\tstartpos\\tendpos\\tnMaj1_A\\tnMin1_A\\tfrac1_A\\tnMaj2_A\\tnMin2_A\\tfrac2_A\\n1\\t1\\t249000000\\t1\\t1\\t1\\tNA\\tNA\\tNA\\n' > ${meta.tumour_name}_copynumber.txt
    cp ${meta.tumour_name}_copynumber.txt ${meta.tumour_name}_copynumber_extended.txt
    printf 'purity\\tploidy\\tpsi\\n0.7\\t2.1\\t2.05\\n' > ${meta.tumour_name}_purity_ploidy.txt
    printf 'rho\\tpsi\\tploidy\\tdistance\\tis.best\\nASCAT\\t0.7\\t2.05\\t2.1\\tNA\\tNA\\nFRAC_GENOME\\t0.7\\t2.05\\t2.1\\t0.05\\tTRUE\\nREF_SEG\\t0.7\\t2.05\\t2.1\\t0.06\\tFALSE\\n' > ${meta.tumour_name}_rho_and_psi.txt
    # stand-ins for intermediates, to exercise the cleanup
    touch ${meta.tumour_name}_mutantBAF.tab ${meta.tumour_name}_mutantLogR_gcCorrected.tab \\
          ${meta.tumour_name}_alleleFrequencies_chr1.txt impute_info.local.txt
    mkdir -p tmp_phasing && touch tmp_phasing/chr1.vcf
    ${battenbergCleanup(meta)}
    """
}
