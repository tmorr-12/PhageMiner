process PHAROKKA {
    // https://github.com/gbouras13/pharokka
    tag "${ID}"
    label "large"

    container "quay.io/biocontainers/pharokka:1.10.1--pyhdfd78af_0"

    input:
    tuple val(ID), path(vir_fa), path(provir_fa)
    path(pharokka_db)

    output:
    tuple val(ID), path("${ID}_pharokka.gbk"), emit: pharokka_gbk_ch

    script:
    """
    cat ${vir_fa} >> ${provir_fa}
    mkdir pharokka_out

    pharokka run \\
        -i ${provir_fa} \\
        -o pharokka_out \\
        -f \\
        -d ${pharokka_db} \\
        -t ${task.cpus}
    
    mv pharokka_out/pharokka.gbk ${ID}_pharokka.gbk
    """

    stub:
    """
    touch ${ID}_pharokka.gbk
    """
}

process PHAROKKA_DB_DOWNLOAD {
    // https://github.com/gbouras13/pharokka#quick-start
    tag "v1.8.0"

    container "quay.io/biocontainers/pharokka:1.10.1--pyhdfd78af_0"

    storeDir "${params.outdir}/databases"

    output:
    path("pharokka_db"), emit: pharokka_db

    script:
    """
    mkdir pharokka_db
    pharokka install -o ./pharokka_db
    """

    stub:
    """
    mkdir pharokka_db
    touch pharokka_db/db
    """
}