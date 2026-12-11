#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions"
include { GENOMAD as GENOMAD_CONTIGS } from "./modules/genomad"
include { GENOMAD as GENOMAD_BUBBLES } from "./modules/genomad"
include { TATTLETAIL_LITE } from "./modules/tattletail"
include { BUBBLE_CHAINS } from "./modules/bubble_chains"
include { CHECKV } from "./modules/checkv"
include { FILTER_VIRAL_CONTIGS } from "./modules/filter_viral_contigs"

include { FETCH_DATABASES } from "./subworkflows/fetch_databases"
include { PHANNOTATION } from "./subworkflows/phannotation"

workflow {

    input_ch = setInputChannel()

    FETCH_DATABASES()

    genomad_db_ch = FETCH_DATABASES.out.genomad_db_ch
    checkv_db_ch = FETCH_DATABASES.out.checkv_db_ch
    vcontact3_db_ch = FETCH_DATABASES.out.vcontact3_db_ch
    pharokka_db_ch = FETCH_DATABASES.out.pharokka_db_ch
    phold_db_ch = FETCH_DATABASES.out.phold_db_ch
    defensefinder_models_ch = FETCH_DATABASES.out.defensefinder_models_ch

    GENOMAD_CONTIGS(input_ch, genomad_db_ch)
    TATTLETAIL_LITE(input_ch)

    BUBBLE_CHAINS(input_ch)
    GENOMAD_BUBBLES(BUBBLE_CHAINS.out.iterations, genomad_db_ch)

    // CHECKV(genomad_fna_ch, checkv_db_ch)

    // input_ch.map { it[0] }.collect().set { ids_ch }

    // PHANNOTATION(
    //     CHECKV.out.checkv_fna_ch,
    //     ids_ch,
    //     pharokka_db_ch,
    //     phold_db_ch,
    //     vcontact3_db_ch,
    //     defensefinder_models_ch
    // )

    // FILTER_VIRAL_CONTIGS(
    //     CHECKV.out.checkv_summary_ch,
    //     CHECKV.out.checkv_fna_ch
    // )
    
}