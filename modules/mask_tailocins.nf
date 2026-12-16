process MASK_TAILOCINS {
    tag "${ID}"
    label "small"

    // container "" //update container to contain tailocin yaml stuff

    input:
    tuple val(ID), path(query), path(genomad_fna)

    output:
    tuple val(ID), path("${ID}_masked.fna"), emit: mask_out_ch
    path("${ID}_clusters.tsv"), emit: clusters
    path("${ID}_cluster_evaluation.tsv"), emit: cluster_eval
    // tuple val(""), eval(command), topic: versions

    script:
    def command = "${projectDir}/bin/mask_tailocins.py"
    // query is contigs or gfa permutations
    """
    ${command} \\
        -i ${ID} \\
        -q ${query} \\
        -m ${params.db_accessions} \\
        -d ${params.tailocin_dmnd} \\
        -g ${genomad_fna}
    """

    stub:
    """
    touch ${ID}_masked.fna ${ID}_clusters.tsv ${ID}_cluster_evaluation.tsv
    """
}