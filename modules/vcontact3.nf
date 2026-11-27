process VCONTACT3 {
    // https://vcontact3.readthedocs.io/en/latest/index.html
    tag "vcontact3"
    label "mega"

    container "quay.io/biocontainers/vcontact3:3.1.4--pyhdfd78af_1"

    publishDir "${params.outdir}"

    input:
    path(fastas, stageAs: "fastas/*")
    path(vcontact3_db)
    val(ids)

    output:
    path("classification.csv")

    script:
    """
    for file in fastas/*; do
        cat \${file} >> vcontact3_in.fna
    done 

    vcontact3 run \\
        --nucleotide vcontact3_in.fna \\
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
    vcontact3 prepare_databases --get-version latest --set-location .
    """

    stub:
    """
    mkdir v230
    touch v230/refseq.mmseq
    """
}
