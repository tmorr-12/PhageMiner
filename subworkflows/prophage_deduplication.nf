#!/usr/bin/env nextflow

include { COLLAPSE_CHAINS } from '../modules/collapse_chains'

workflow PROPHAGE_DEDUPLICATION {

    take:
    gfa_ch
    genomad_out_ch

    main:
    COLLAPSE_CHAINS(gfa_ch, genomad_out_ch)

    emit:


}