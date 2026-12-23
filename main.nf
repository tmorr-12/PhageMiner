#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions"

include { FETCH_DATABASES } from "./subworkflows/fetch_databases"
include { SCREEN_GENOMES } from "./subworkflows/screen_genomes"
include { PHANNOTATION } from "./subworkflows/phannotation"

workflow {

    input_ch = setInputChannel()
    fna_ch = input_ch.map { it -> it[0..1]}
    gfa_ch = input_ch.map { it -> it[0,2]}

    FETCH_DATABASES()

    genomad_db_ch = FETCH_DATABASES.out.genomad_db_ch
    checkv_db_ch = FETCH_DATABASES.out.checkv_db_ch
    vcontact3_db_ch = FETCH_DATABASES.out.vcontact3_db_ch
    pharokka_db_ch = FETCH_DATABASES.out.pharokka_db_ch
    phold_db_ch = FETCH_DATABASES.out.phold_db_ch
    defensefinder_models_ch = FETCH_DATABASES.out.defensefinder_models_ch

    SCREEN_GENOMES(
        fna_ch,
        gfa_ch,
        genomad_db_ch,
        checkv_db_ch
    )

    PHANNOTATION(
        SCREEN_GENOMES.out.prophages,
        pharokka_db_ch,
        phold_db_ch,
        vcontact3_db_ch,
        defensefinder_models_ch
    )
    
}