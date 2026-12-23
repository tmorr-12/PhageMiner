#!/usr/bin/env nextflow

include { PHAROKKA } from "../modules/pharokka"
include { PHOLD } from "../modules/phold"
include { VCONTACT3 } from "../modules/vcontact3"
include { ABRICATE } from "../modules/abricate"
include { DEFENSE_FINDER } from "../modules/defensefinder"

workflow PHANNOTATION {

    take:
    prophages
    pharokka_db_ch
    phold_db_ch
    vcontact3_db_ch
    defensefinder_models_ch

    main:
    vct3_in_ch = prophages
        .map { it -> it[1] }
        .collect()

    VCONTACT3(vct3_in_ch, vcontact3_db_ch)

    ABRICATE(prophages)
    DEFENSE_FINDER(prophages, defensefinder_models_ch)

    PHAROKKA(prophages, pharokka_db_ch)
    phold_in_ch = PHAROKKA.out.pharokka_gbk_ch

    PHOLD(phold_in_ch, phold_db_ch)

    emit:
    assignments_out_ch = VCONTACT3.out.assignments_out_ch
    abricate_out_ch = ABRICATE.out.abricate_out_ch
    defense_genes_ch = DEFENSE_FINDER.out.defense_genes_ch
    phold_out_ch = PHOLD.out.phold_out_ch

}