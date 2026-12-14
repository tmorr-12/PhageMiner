process BUBBLE_CHAINS {
    tag "${ID}"
    label "small"

    publishDir "${params.outdir}/bubble_chain_iterations", pattern: "*.fna"

    input:
    tuple val(ID), path(gfa)

    output:
    tuple val("${ID}_bubble"), path("${ID}_iterations.fna"), emit: iterations

    script:
    def command = "${projectDir}/bin/bubble_chains.py"
    """
    ${command} \\
        --gfa ${gfa} \\
        --outfile ${ID}_iterations.fna \\
        --verbose
    """

    stub:
    """
    touch ${ID}_iterations.fna
    """
}
