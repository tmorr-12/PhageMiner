process GENOMAD {
    // https://github.com/apcamargo/genomad
    tag "${ID}"
    label "medium"

    container "quay.io/biocontainers/genomad:1.12.0--pyhdfd78af_0"

    publishDir "${params.outdir}/genomad", pattern: "*_virus_*.tsv"

    input:
    tuple val(ID), path(contigs)
    path genomad_db
    val(MODE)

    output:
    tuple val(ID), path("${ID}_${MODE}_virus.fna"), emit: genomad_fna_ch
    tuple val(ID), path("${ID}_${MODE}_virus_summary.tsv"), emit: genomad_summary
    tuple val(ID), path("${ID}_${MODE}_virus_genes.tsv"), emit: genomad_genes
    tuple val('genomad'), eval("genomad --version | sed 's/^.*geNomad, version //; s/ .*//'"), topic: versions

    script:
    """
    mkdir -p genomad_out

    genomad end-to-end \\
        --conservative \\
        --cleanup \\
        ${contigs} \\
        genomad_out \\
        ${genomad_db}

    sed 's/^>/>${ID}_/' genomad_out/${ID}*_summary/${ID}*_virus.fna > ${ID}_${MODE}_virus.fna

    awk -v id="${ID}" 'BEGIN{FS=OFS="\\t"} NR==1{print; next} {\$1=id"_"\$1; print}' \\
        genomad_out/${ID}*_summary/${ID}*_virus_summary.tsv > ${ID}_${MODE}_virus_summary.tsv

    mv genomad_out/${ID}_*summary/${ID}*_virus_genes.tsv ${ID}_${MODE}_virus_genes.tsv
    """

    stub:
    """
    touch ${ID}_${MODE}_virus.fna ${ID}_${MODE}_virus_summary.tsv ${ID}_${MODE}_virus_genes.tsv
    """
}

process GENOMAD_DB_DOWNLOAD {
    // https://github.com/apcamargo/genomad
    tag "genomad_db"

    container "quay.io/biocontainers/genomad:1.12.0--pyhdfd78af_0"

    storeDir "${params.outdir}/databases"

    output:
    path("genomad_db"), emit: genomad_db

    script:
    """
    genomad download-database .
    """

    stub:
    """
    mkdir genomad_db
    touch genomad_db/genomad_db
    """
}