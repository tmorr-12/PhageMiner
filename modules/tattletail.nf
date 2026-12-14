process TATTLETAIL_LITE {
    // https://github.com/xthua/TattleTail
    tag "${ID}"
    label "large"

    container "ghcr.io/tmorr-12/tattletail:v1.0.1_6"

    publishDir "${params.outdir}/tattletail", pattern: "*_cluster*.tsv"

    input:
    tuple val(ID), path(contigs)

    output:
    tuple val(ID), path(contigs), path("${ID}_cluster_evaluation.tsv"), emit: tattletail_out_ch
    tuple val(ID), path(contigs), path("${ID}_clusters.tsv"), emit: tattletail_clusters
    // tuple val(""), eval(), topic: versions

    script:
    """
    mkdir -p out

    TattleTail_lite.py \\
        -i ${ID} \\
        -q ${contigs} \\
        -d /opt/tattletail_lite/database_tailocin.fasta \\
        -b /opt/tattletail_lite/database_tailocin/database_tailocin \\
        -o out

    mv out/${ID}_clusters.tsv ${ID}_clusters.tsv 
    mv out/${ID}_cluster_evalutation.tsv ${ID}_cluster_evaluation.tsv 
    """

    stub:
    """
    touch ${ID}_cluster_evaluation.tsv ${ID}_clusters.tsv
    """
}