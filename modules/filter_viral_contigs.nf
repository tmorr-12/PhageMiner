process FILTER_VIRAL_CONTIGS {
    tag "${ID}"
    label "minimal"

    container "quay.io/biocontainers/pandas:2.2.1"

    publishDir "${params.outdir}", pattern: "*_filtered.fna"

    input:
    tuple val(ID), path(genomad_summary), path(checkv_summary), path(vir_fna), path(provir_fna)

    output:
    tuple val(ID), path("${ID}_filtered.fna")

    script:
    def command = "${projectDir}/bin/filter_viral_contigs.py"
    """
    ${command} \\
        --id ${ID} \\
        --genomad_summary ${genomad_summary} \\
        --checkv_summary ${checkv_summary} \\
        --checkv_viral_fasta ${vir_fna} \\
        --checkv_proviral_fasta ${provir_fna} \\
        --min_hallmarks ${params.min_hallmarks} \\
        --min_viral_genes ${params.min_viral_genes} \\
        --min_completeness ${params.min_completeness}
    """

    stub:
    """
    touch ${ID}_filtered.fna
    """
}