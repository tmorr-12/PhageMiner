#!/usr/bin/env nextflow

include { setInputChannel } from "./modules/helper_functions"
include { GENOMAD as GENOMAD_CONTIGS;
          GENOMAD as GENOMAD_BUBBLES } from "./modules/genomad"
include { TATTLETAIL_LITE as TATTLETAIL_CONTIGS;
          TATTLETAIL_LITE as TATTLETAIL_BUBBLES } from "./modules/tattletail"
include { BUBBLE_CHAINS } from "./modules/bubble_chains"
include { DEREPLICATE_CHAINS } from "./modules/dereplicate_chains"
include { MMSEQS2 } from "./modules/mmseqs2"
include { MASK_TAILOCINS } from "./modules/mask_tailocins"
include { CHECKV } from "./modules/checkv"
include { FILTER_VIRAL_CONTIGS } from "./modules/filter_viral_contigs"

include { FETCH_DATABASES } from "./subworkflows/fetch_databases"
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

    GENOMAD_CONTIGS(contigs_ch, genomad_db_ch, "contigs")
    TATTLETAIL_CONTIGS(contigs_ch)

    BUBBLE_CHAINS(gfa_ch)
    | MMSEQS2

    GENOMAD_BUBBLES(MMSEQS2.out.rep_seq, genomad_db_ch, "bubbles")
    GENOMAD_BUBBLES.out.genomad_genes
        .join(BUBBLE_CHAINS.out.iterations)
        .set { derep_in_ch }

    DEREPLICATE_CHAINS(derep_in_ch)
    DEREPLICATE_CHAINS.out.derep_out_ch
        .filter { it -> it[2].trim() == 'YES' }
        .map { it -> it[0..1] }
        .set { tattle_in_ch }

    TATTLETAIL_BUBBLES(tattle_in_ch)

    TATTLETAIL_CONTIGS.out.tattletail_out_ch
        .mix(TATTLETAIL_BUBBLES.out.tattletail_out_ch)
        .set { mask_in_ch }

    MASK_TAILOCINS(mask_in_ch)

    // need much better logging in all python scripts as its inadequate to inform the user whats happening
    // filtered bubbles nned different checkv filtering, currently theyre all slushed togeter but this is wrong

    CHECKV(MASK_TAILOCINS.out.mask_out_ch, checkv_db_ch)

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