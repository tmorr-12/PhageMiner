process SEQKIT_RMDUP {
    // https://bioinf.shenwei.me/seqkit/usage/#rmdup
    tag "seqkit_rmdup"
    label "tiny"

    container "quay.io/biocontainers/seqkit:2.14.0--hb192632_0"

    input:
    path(fastas, stageAs: "fastas/*")

    output:
    path("clean.fna"), emit: vir_mfa

    script:
    """
    for file in fastas/*; do
        cat \${file} >> seqs.fna
    done 

    seqkit rmdup \\
        -s \\
        -o clean.fna \\
        seqs.fna
    """

    stub:
    """
    touch clean.fna
    """
}