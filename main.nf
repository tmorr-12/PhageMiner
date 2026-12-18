#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions"
include { GENOMAD_CONTIGS;
          GENOMAD_CHAINS } from "./modules/genomad"
include { MASK_TAILOCINS as MT_CONTIGS;
          MASK_TAILOCINS as MT_CHAINS } from "./modules/mask_tailocins"
include { BUBBLE_CHAINS } from "./modules/bubble_chains"
include { CHECKV } from "./modules/checkv"
include { FILTER_VIRAL_CONTIGS } from "./modules/filter_viral_contigs"

include { FETCH_DATABASES } from "./subworkflows/fetch_databases"
include { PHANNOTATION } from "./subworkflows/phannotation"

workflow {

    input_ch = setInputChannel()
    contigs_ch = input_ch.map { it -> it[0..1]}
    gfa_ch = input_ch.map { it -> it[0,2]}

    FETCH_DATABASES()

    genomad_db_ch = FETCH_DATABASES.out.genomad_db_ch
    checkv_db_ch = FETCH_DATABASES.out.checkv_db_ch
    vcontact3_db_ch = FETCH_DATABASES.out.vcontact3_db_ch
    pharokka_db_ch = FETCH_DATABASES.out.pharokka_db_ch
    phold_db_ch = FETCH_DATABASES.out.phold_db_ch
    defensefinder_models_ch = FETCH_DATABASES.out.defensefinder_models_ch

    GENOMAD_CONTIGS(contigs_ch, genomad_db_ch)
    mask_contigs_in_ch = contigs_ch.join(GENOMAD_CONTIGS.out.genomad_fna_ch)
    MT_CONTIGS(mask_contigs_in_ch)

    BUBBLE_CHAINS(gfa_ch, genomad_db_ch)

    GENOMAD_CHAINS(BUBBLE_CHAINS.out.derep_fna_ch, genomad_db_ch)
    mask_chains_in_ch = BUBBLE_CHAINS.out.derep_fna_ch
        .join(GENOMAD_CHAINS.out.genomad_fna_ch)
    MT_CHAINS(mask_chains_in_ch)

    // dont know if mask tailocins will work on derep bubble chain output as may miss flanking genes? adapt it
    // need to combine MT_CONTIGS and MT_CHAINS
    CHECKV(
        MASK_TAILOCINS.out.mask_out_ch, 
        checkv_db_ch
    )

    FILTER_VIRAL_CONTIGS(
        CHECKV.out.checkv_summary_ch,
        CHECKV.out.checkv_fna_ch
    )

    // input_ch.map { it[0] }.collect().set { ids_ch }

    // PHANNOTATION(
    //     CHECKV.out.checkv_fna_ch,
    //     ids_ch,
    //     pharokka_db_ch,
    //     phold_db_ch,
    //     vcontact3_db_ch,
    //     defensefinder_models_ch
    // )
    
}