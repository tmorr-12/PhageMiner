process ABRICATE {
    // https://github.com/tseemann/ABRICATE
    tag "${ID}"
    label "tiny"

    container "quay.io/biocontainers/abricate:1.4.0--h05cac1d_0"

    publishDir "${params.outdir}/abricate", pattern: "*.tsv"

    input:
    tuple val(ID), path(vir_fna), path(provir_fna)

    output:
    tuple val(ID), path("${ID}_vfdb.tsv"), path("${ID}_card.tsv"), emit: abricate_out_ch

    script:
    """
    echo ${vir_fna} >> fofn.txt
    echo ${provir_fna} >> fofn.txt

    abricate --db vfdb --fofn fofn.txt > ${ID}_vfdb.tsv
    abricate --db card --fofn fofn.txt > ${ID}_card.tsv
    """

    stub:
    """
    touch ${ID}_vfdb.tsv ${ID}_card.tsv
    """
}