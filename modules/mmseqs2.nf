process MMSEQS2 {
    // https://github.com/soedinglab/mmseqs2
    tag "${ID}"
    label "medium"

    container "quay.io/biocontainers/mmseqs2:20.ae60e--he833c27_0"

    publishDir "${params.outdir}/mmseqs2"

    input:
    tuple val(ID), path(fasta), path(gfa)

    output:
    tuple val(ID), path("${ID}_cluster_rep_seq.fasta"), path(gfa), emit: rep_seq
    // tuple val(""), eval(command), topic: versions

    script:
    """
    mmseqs easy-cluster \\
        ${fasta} \\
        ${ID}_cluster tmp \\
        --min-seq-id 0.5 \\
        -c 0.8 \\
        --cov-mode 1 \\
        --threads ${task.cpus}
    """

    stub:
    """
    touch ${ID}_cluster_rep_seq.fasta ${ID}_cluster_all_seqs.fasta ${ID}_cluster_cluster.tsv
    """
}