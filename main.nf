#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions.nf"
include { GENOMAD 
          GENOMAD_DB_DOWNLOAD } from "./modules/genomad.nf"
include { CHECKV 
          CHECKV_DB_DOWNLOAD } from "./modules/checkv.nf"
include { PHAROKKA 
          PHAROKKA_DB_DOWNLOAD } from "./modules/pharokka.nf"
include { PHOLD 
          PHOLD_DB_DOWNLOAD } from "./modules/phold.nf"
include { SEQKIT_RMDUP } from "./modules/seqkit.nf"
include { VCONTACT3 
          VCONTACT3_DB_DOWNLOAD } from "./modules/vcontact3.nf"

workflow {

    input_ch = setInputChannel()

    if (!params.genomad_db) {
        GENOMAD_DB_DOWNLOAD()
    }
    if (!params.checkv_db) {
        CHECKV_DB_DOWNLOAD()
    }
    if (!params.vcontact3_db) {
        VCONTACT3_DB_DOWNLOAD()
    }
    if (!params.pharokka_db) {
        PHAROKKA_DB_DOWNLOAD()
    }
    if (!params.phold_db) {
        PHOLD_DB_DOWNLOAD()
    }

    genomad_db_ch = params.genomad_db ? Channel.value(file(params.genomad_db, checkIfExists: true)) : GENOMAD_DB_DOWNLOAD.out.genomad_db
    checkv_db_ch = params.checkv_db ? Channel.value(file(params.checkv_db, checkIfExists: true)) : CHECKV_DB_DOWNLOAD.out.checkv_db
    vcontact3_db_ch = params.vcontact3_db ? Channel.value(file(params.vcontact3_db, checkIfExists: true)) : VCONTACT3_DB_DOWNLOAD.out.vcontact3_db
    pharokka_db_ch = params.pharokka_db ? Channel.value(file(params.pharokka_db, checkIfExists: true)) : PHAROKKA_DB_DOWNLOAD.out.pharokka_db
    phold_db_ch = params.phold_db ? Channel.value(file(params.phold_db, checkIfExists: true)) : PHOLD_DB_DOWNLOAD.out.phold_db

    GENOMAD(input_ch, genomad_db_ch)

    genomad_fna_ch = GENOMAD.out.genomad_fna_ch
    genomad_summary_ch = GENOMAD.out.genomad_summary

    CHECKV(genomad_fna_ch, checkv_db_ch)
    CHECKV.out.checkv_fna_ch.set { checkv_fna_ch }

    PHAROKKA(checkv_fna_ch, pharokka_db_ch)
    PHOLD(PHAROKKA.out.pharokka_gbk_ch, phold_db_ch)

    checkv_fna_ch
        .map { it[1..2] }
        .collect()
        .set { vir_fna_ch }
    
    SEQKIT_RMDUP(vir_fna_ch).set { vir_mfa }

    input_ch
        .map { it[0] }
        .collect()
        .set { ids_ch }

    VCONTACT3(vir_mfa, vcontact3_db_ch, ids_ch)
    
}