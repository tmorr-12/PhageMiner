process FILTER_VIRAL_CONTIGS {
    tag "${ID}"
    label "minimal"

    container "ghcr.io/tmorr-12/bio-env:0.0.1"

    input:
    tuple val(ID), path(checkv_summary), path(vir_fna), path(provir_fna)

    output:
    tuple val(ID), path("${ID}_filtered.fna"), emit: passed_ch

    script:
    def command = "${projectDir}/bin/filter_viral_contigs.py"
    """
    ${command} \\
        --id ${ID} \\
        --checkv_summary ${checkv_summary} \\
        --checkv_viral_fasta ${vir_fna} \\
        --checkv_proviral_fasta ${provir_fna} \\
        --min_completeness ${params.min_completeness}
    """

    stub:
    """
    touch ${ID}_filtered.fna
    """
}