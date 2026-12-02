#!/usr/bin/env nextflow

include { GENOMAD_DB_DOWNLOAD } from "../modules/genomad.nf"
include { CHECKV_DB_DOWNLOAD } from "../modules/checkv.nf"
include { PHAROKKA_DB_DOWNLOAD } from "../modules/pharokka.nf"
include { PHOLD_DB_DOWNLOAD } from "../modules/phold.nf"
include { VCONTACT3_DB_DOWNLOAD } from "../modules/vcontact3.nf"
include { DEFENSE_FINDER_MODELS_DOWNLOAD } from '../modules/defensefinder.nf'

workflow FETCH_DATABASES {

    main:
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
    if (!params.defensefinder_models) {
        DEFENSE_FINDER_MODELS_DOWNLOAD()
    }

    emit:
    genomad_db_ch = params.genomad_db ? Channel.value(file(params.genomad_db, checkIfExists: true)) : GENOMAD_DB_DOWNLOAD.out.genomad_db
    checkv_db_ch = params.checkv_db ? Channel.value(file(params.checkv_db, checkIfExists: true)) : CHECKV_DB_DOWNLOAD.out.checkv_db
    vcontact3_db_ch = params.vcontact3_db ? Channel.value(file(params.vcontact3_db, checkIfExists: true)) : VCONTACT3_DB_DOWNLOAD.out.vcontact3_db
    pharokka_db_ch = params.pharokka_db ? Channel.value(file(params.pharokka_db, checkIfExists: true)) : PHAROKKA_DB_DOWNLOAD.out.pharokka_db
    phold_db_ch = params.phold_db ? Channel.value(file(params.phold_db, checkIfExists: true)) : PHOLD_DB_DOWNLOAD.out.phold_db
    defensefinder_models_ch = params.defensefinder_models ? Channel.value(file(params.defensefinder_models, checkIfExists: true)) : DEFENSE_FINDER_MODELS_DOWNLOAD.out.defensefinder_models

}