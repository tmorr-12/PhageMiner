#!/usr/bin/env nextflow

include { PHAROKKA } from "../modules/pharokka.nf"
include { PHOLD } from "../modules/phold.nf"
include { SEQKIT_RMDUP } from "../modules/seqkit.nf"
include { VCONTACT3 } from "../modules/vcontact3.nf"
include { ABRICATE } from "../modules/abricate.nf"
include { DEFENSE_FINDER } from "../modules/defensefinder.nf"

workflow PHANNOTATION {

    take:
    checkv_fna_ch
    ids_ch
    pharokka_db_ch
    phold_db_ch
    vcontact3_db_ch
    defensefinder_models_ch

    main:
    ABRICATE(checkv_fna_ch)
    DEFENSE_FINDER(
        checkv_fna_ch, 
        defensefinder_models_ch
    )

    PHAROKKA(
        checkv_fna_ch, 
        pharokka_db_ch
    )

    PHOLD(
        PHAROKKA.out.pharokka_gbk_ch, 
        phold_db_ch
    )

    checkv_fna_ch
        .map { it[1..2] }
        .collect()
        .set { vir_fna_ch }
    
    SEQKIT_RMDUP(vir_fna_ch).set { vir_mfa }

    VCONTACT3(vir_mfa, vcontact3_db_ch, ids_ch)

}