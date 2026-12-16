#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions"
include { GENOMAD } from "./modules/genomad"
include { MASK_TAILOCINS } from "./modules/mask_tailocins"
include { CHECKV } from "./modules/checkv"
include { FILTER_VIRAL_CONTIGS } from "./modules/filter_viral_contigs"

include { FETCH_DATABASES } from "./subworkflows/fetch_databases"
include { SYNTHETIC_RECONSTRUCTION } from "./subworkflows/synthetic_reconstruction"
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

    GENOMAD(contigs_ch, genomad_db_ch, "contigs")
    mask_in_ch = contigs_ch.join(GENOMAD.out.genomad_fna_ch)
    MASK_TAILOCINS(mask_in_ch)

    // SYNTHETIC_RECONSTRUCTION(
    //     gfa_ch,
    //     genomad_db_ch
    // )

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