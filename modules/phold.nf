process PHOLD {
    // https://github.com/gbouras13/phold
    tag "${ID}"
    label "large"

    container "quay.io/biocontainers/phold:1.3.0--pyhdfd78af_0"

    publishDir "${params.outdir}/phold"

    input:
    tuple val(ID), path(pharokka_gbk)
    path(phold_db)

    output:
    tuple val(ID), path("phold_out")

    script:
    """
    mkdir phold_out

    phold run \\
        -i ${pharokka_gbk} \\
        -o phold_out \\
        -f \\
        --cpu \\
        -t ${task.cpus}
    """

    stub:
    """
    mkdir phold_out
    """
}

process PHOLD_DB_DOWNLOAD {
    // https://github.com/gbouras13/phold#quick-start
    tag "v1.8.0"
    label "large"

    container "quay.io/biocontainers/phold:1.3.0--pyhdfd78af_0"

    storeDir "${params.outdir}/databases"

    output:
    path("phold_db"), emit: pharokka_db

    script:
    """
    export HOME=\$PWD/phold_db
    phold install -t ${task.cpus}
    """

    stub:
    """
    mkdir pharokka_db
    touch pharokka_db/db
    """
}