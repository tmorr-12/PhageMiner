process PHOLD {
    // https://github.com/gbouras13/phold
    tag "${ID}"
    label "huge"

    container "quay.io/biocontainers/phold:1.3.0--pyhdfd78af_0"

    publishDir "${params.outdir}/phold"

    input:
    tuple val(ID), path(pharokka_gbk)
    path(phold_db)

    output:
    tuple val(ID), path("${ID}_phold.gbk"), emit: phold_out_ch

    script:
    """
    mkdir phold_out

    phold run \\
        -i ${pharokka_gbk} \\
        -o phold_out \\
        -d ${phold_db} \\
        -f \\
        --cpu \\
        -t ${task.cpus}

    mv phold_out/phold.gbk ${ID}_phold.gbk
    """

    stub:
    """
    touch ${ID}_phold.gbk
    """
}

process PHOLD_DB_DOWNLOAD {
    // https://github.com/gbouras13/phold#quick-start
    tag "v1.8.0"
    label "large"

    container "quay.io/biocontainers/phold:1.3.0--pyhdfd78af_0"

    storeDir "${params.outdir}/databases"

    output:
    path("phold_db"), emit: phold_db

    script:
    """
    phold install \\
        -d phold_db \\
        -t ${task.cpus}
    """

    stub:
    """
    mkdir phold_db
    touch phold_db/db
    """
}