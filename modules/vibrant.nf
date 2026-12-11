process VIBRANT {
    // https://docs.seqera.io/nextflow/process
    tag "${ID}"
    label "large"

    container "quay.io/biocontainers/vibrant:1.2.1--hdfd78af_4"

    publishDir "${params.outdir}/vibrant", pattern: ""

    input:
    tuple val(ID), path(contigs)
    path(vibrant_db)

    output:
    tuple val(ID) ... , emit: vibrant_out_ch
    tuple val("vibrant"), eval("VIBRANT_run.py --version | cut -d ' ' -f 1"), topic: versions

    script:
    """
    VIBRANT_run.py \\
        -i ${contigs} \\
        -d ${vibrant_db}/databases/ \\
        -m ${vibrant_db}/files/ \\
        -no_plot \\
        -t ${task.cpus}
    """

    stub:
    """

    """
}

process VIBRANT_DB_DOWNLOAD {
    // https://docs.seqera.io/nextflow/process
    tag "vibrant_db"

    container "quay.io/biocontainers/vibrant:1.2.1--hdfd78af_4"

    storeDir "${params.outdir}/databases"

    output:
    path("db name"), emit: *_db

    script:
    """
    download-db.sh
    """

    stub:
    """
    
    """
}