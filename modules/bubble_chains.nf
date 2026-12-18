process BUBBLE_CHAINS {
    tag "${ID}"
    label "medium"

    // container ""

    // publishDir "${params.outdir}/bubble_chains", pattern: "*.fna" // work out which file to save here

    input:
    tuple val(ID), path(gfa)
    path(genomad_db_ch)

    output:
    tuple val(ID), path("${ID}_derep.fna"), emit: derep_fna_ch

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
