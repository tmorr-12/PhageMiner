#!/usr/bin/env nextflow

include { BUBBLE_CHAINS } from "../modules/bubble_chains"
include { MMSEQS2 } from "../modules/mmseqs2"
include { GENOMAD } from "../modules/genomad"
include { DEREPLICATE_CHAINS } from "../modules/dereplicate_chains"
include { MASK_TAILOCINS } from "../modules/mask_tailocins"

workflow SYNTHETIC_RECONSTRUCTION {

    take:
    gfa_ch
    genomad_db_ch

    main:
    BUBBLE_CHAINS(gfa_ch)
    
    MMSEQS2(BUBBLE_CHAINS.out.iterations)

    GENOMAD(MMSEQS2.out.rep_seq, genomad_db_ch, "bubbles")

    GENOMAD.out.genomad_genes
        .join(BUBBLE_CHAINS.out.iterations)
        .set { derep_in_ch }

    DEREPLICATE_CHAINS(derep_in_ch)

    DEREPLICATE_CHAINS.out.derep_out_ch
        .filter { it -> it[2].trim() == 'YES' }
        .map { it -> it[0..1] }
        .set { tattle_in_ch }

    MASK_TAILOCINS(tattle_in_ch)   

}