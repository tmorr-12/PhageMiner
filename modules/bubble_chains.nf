process BUBBLE_CHAINS {
    tag "${ID}_bubble"
    label "medium"

    container "ghcr.io/tmorr-12/bubble_chains:0.0.1"

    // publishDir "${params.outdir}/bubble_chains", pattern: "*.fna" // work out which file to save here

    input:
    tuple val(ID), path(gfa)
    path(genomad_db)

    output:
    tuple val("${ID}_bubble"), path("${ID}_derep.fna"), emit: derep_fna_ch

    script:
    def command = "${projectDir}/bin/bubble_chains.py"
    """
    mkdir -p ${ID}_chains

    ${command} \\
        --id ${ID} \\
        --gfa ${gfa} \\
        --outdir ${ID}_chains \\
        --length_cutoff ${params.length_cutoff} \\
        --min_length ${params.min_length} \\
        --max_paths ${params.max_paths} \\
        --seed ${params.seed} \\
        --threads ${task.cpus} \\
        --min_seq_id ${params.min_seq_id} \\
        --coverage ${params.coverage} \\
        --cov_mode ${params.cov_mode} \\
        --genomad_db ${genomad_db} \\
        --mode ${params.genomad_mode} \\
        --verbose
    """

    stub:
    """
    touch ${ID}_derep.fna
    """
}
