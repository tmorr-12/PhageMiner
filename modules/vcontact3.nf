process VCONTACT3 {
    // https://vcontact3.readthedocs.io/en/latest/index.html
    tag "vcontact3"
    label "mega"

    container "quay.io/biocontainers/vcontact3:3.1.4--pyhdfd78af_1"

    publishDir "${params.outdir}"

    input:
    path(fastas, stageAs: "fastas/*")
    path(vcontact3_db)

    output:
    path("final_assignments.csv"), emit: assignments_out_ch

    script:
    """
    for file in fastas/*; do
        cat \${file} >> seqs.fna
    done 

    vcontact3 run \\
        --nucleotide seqs.fna \\
        --output vcontact3_results \\
        --db-version 230 \\
        -d ${vcontact3_db} \\
        -t ${task.cpus}

    mv vcontact3_results/exports/final_assignments.csv final_assignments.csv
    """

    stub:
    """
    touch final_assignments.csv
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
