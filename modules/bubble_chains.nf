process BUBBLE_CHAINS {
    tag "${ID}"
    label "small"

    publishDir "${params.outdir}/bubble_chain_iterations", pattern: "*.fna"

    input:
    tuple val(ID), path(contigs), path(gfa)

    output:
    tuple val(ID), path("${ID}.fna"), path(gfa), emit: iterations

    script:
    def command = "${projectDir}/bin/bubble_chains.py"
    """
    ${command} \\
        --gfa ${gfa} \\
        --outfile ${ID}.fna \\
        --verbose
    """

    stub:
    """
    touch ${ID}.fna
    """
}