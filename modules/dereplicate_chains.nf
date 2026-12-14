process DEREPLICATE_CHAINS {
    tag "${ID}"
    label "small"

    container "ghcr.io/tmorr-12/bio-env:0.0.1"

    publishDir "${params.outdir}/bubble_chain_iterations", pattern: "*.fna"

    input:
    tuple val(ID), path(genomad_genes), path(iterations_fa)

    output:
    tuple val(ID), path("${ID}_derep.fna"), stdout, emit: derep_out_ch

    script:
    def command = "${projectDir}/bin/dereplicate_chains.py"
    """
    ${command} \\
        ${genomad_genes} \\
        ${iterations_fa} \\
        ${ID}_derep.fna
    """

    stub:
    """
    touch ${ID}_derep.fna
    """
}