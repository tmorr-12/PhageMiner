#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions"
include { GENOMAD as GENOMAD_CONTIGS } from "./modules/genomad"
include { GENOMAD as GENOMAD_BUBBLES } from "./modules/genomad"
include { TATTLETAIL_LITE } from "./modules/tattletail"
include { BUBBLE_CHAINS } from "./modules/bubble_chains"
include { MMSEQS2 } from "./modules/mmseqs2"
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

    GENOMAD_CONTIGS(input_ch, genomad_db_ch, "contigs")
    TATTLETAIL_LITE(input_ch)

    BUBBLE_CHAINS(input_ch)
    MMSEQS2(BUBBLE_CHAINS.out.iterations)
    GENOMAD_BUBBLES(MMSEQS2.out.rep_seq, genomad_db_ch, "bubbles")

    // i think everything is working as expected
    // next steps is to write process to filter tattletail results out of genomad results
    // also run tattletail on genomad_bubbles output, but play with parameters
    // cluster size is irrelevant and flanking genes are almost guarantted to not be present
    // Need to further cluster bubble chains after mmseqs2 sequences with sytenic regions
    // all syntenic regions then candidates for further analysis
    // if difference between collapsed chains is only snps, then chose sequence with highest completeness
    // if difference is gene order or additional genes / gene lost, then this must be accounted for in logic
    // finally run both genomad contigs and bubble chain identified clusters through checkv and filter
    // 55% completeness and medium quality for contig arm
    // figure out checkv filter values for the bubble arm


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