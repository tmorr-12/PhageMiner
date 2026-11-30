process VCONTACT3 {
    // https://vcontact3.readthedocs.io/en/latest/index.html
    tag "vcontact3"
    label "mega"

    container "quay.io/biocontainers/vcontact3:3.1.4--pyhdfd78af_1"

    publishDir "${params.outdir}"

    input:
    path(vir_mfa)
    path(vcontact3_db)
    val(ids)

    output:
    path("classification.csv")

    script:
    """
    vcontact3 run \\
        --nucleotide ${vir_mfa} \\
        --output vcontact3_results \\
        --db-version 230 \\
        -d ${vcontact3_db} \\
        -t ${task.cpus}

    head -n 1 vcontact3_results/exports/final_assignments.csv > classification.csv
    for id in ${ids.join(' ')}; do
        grep \${id} vcontact3_results/exports/final_assignments.csv >> classification.csv
    done
    """

    stub:
    """
    touch classification.csv
    """
}

process VCONTACT3_DB_DOWNLOAD {
    // https://vcontact3.readthedocs.io/en/latest/quickstart.html
    tag "v230"

    container "quay.io/biocontainers/vcontact3:3.1.6--pyhdfd78af_1"

    storeDir "${params.outdir}/databases"

    output:
    path("v230"), emit: vcontact3_db

    script:
    """
    mkdir vcontact3
    vcontact3 prepare_databases --get-version latest --set-location .
    mv v230 vcontact3
    """

    stub:
    """
    mkdir v230
    touch v230/refseq.mmseq
    """
}
