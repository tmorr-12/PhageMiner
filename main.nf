#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions.nf"
include { GENOMAD } from "./modules/genomad.nf"
include { CHECKV } from "./modules/checkv.nf"
include { FILTER_VIRAL_CONTIGS } from "./modules/filter_viral_contigs.nf"

include { FETCH_DATABASES } from "./subworkflows/fetch_databases.nf"
include { PHANNOTATION } from "./subworkflows/phannotation.nf"

workflow {

    input_ch = setInputChannel()

    FETCH_DATABASES()

    genomad_db_ch = FETCH_DATABASES.out.genomad_db_ch
    checkv_db_ch = FETCH_DATABASES.out.checkv_db_ch
    vcontact3_db_ch = FETCH_DATABASES.out.vcontact3_db_ch
    pharokka_db_ch = FETCH_DATABASES.out.pharokka_db_ch
    phold_db_ch = FETCH_DATABASES.out.phold_db_ch
    defensefinder_models_ch = FETCH_DATABASES.out.defensefinder_models_ch

    GENOMAD(input_ch, genomad_db_ch)

    genomad_fna_ch = GENOMAD.out.genomad_fna_ch
    genomad_summary_ch = GENOMAD.out.genomad_summary

    CHECKV(genomad_fna_ch, checkv_db_ch)

    input_ch.map { it[0] }.collect().set { ids_ch }

    PHANNOTATION(
        CHECKV.out.checkv_fna_ch,
        ids_ch,
        pharokka_db_ch,
        phold_db_ch,
        vcontact3_db_ch,
        defensefinder_models_ch
    )

    FILTER_VIRAL_CONTIGS(
        CHECKV.out.checkv_summary_ch,
        CHECKV.out.checkv_fna_ch
    )
    
}