process MASK_TAILOCINS {
    tag "${ID}"
    label "small"

    container "ghcr.io/tmorr-12/bio-env:0.0.1"

    input:
    tuple val(ID), path(contigs), path(tattle_eval_tsv)

    output:
    tuple val(ID), path("${ID}_masked.fna"), emit: mask_out_ch
    // tuple val(""), eval(command), topic: versions

    script:
    def command = "${projectDir}/bin/mask_tailocins.py"
    """
    if ! grep -q '[^[:space:]]' ${tattle_eval_tsv}; then
        mv ${contigs} ${ID}_masked.fna
    else
        ${command} ${ID} ${contigs} ${tattle_eval_tsv} ${ID}_masked.fna
    fi
    """

    stub:
    """
    touch ${ID}_masked.fna
    """
}