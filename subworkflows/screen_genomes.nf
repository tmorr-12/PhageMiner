#!/usr/bin/env nextflow

include { GENOMAD } from "../modules/genomad"
include { MASK_TAILOCINS } from "../modules/mask_tailocins"
include { BUBBLE_CHAINS } from "../modules/bubble_chains"
include { CHECKV as CV_CONTIGS;
          CHECKV as CV_BUBBLES } from "../modules/checkv"
include { FILTER_VIRAL_CONTIGS } from "../modules/filter_viral_contigs"

workflow SCREEN_GENOMES {

    take:
    fna_ch
    gfa_ch
    genomad_db_ch
    checkv_db_ch

    main:
    GENOMAD(fna_ch, genomad_db_ch)
    mask_contigs_in_ch = fna_ch.join(GENOMAD.out.genomad_fna_ch)
    MASK_TAILOCINS(mask_contigs_in_ch)
    MASK_TAILOCINS.out.mask_out_ch
        .filter { id, fna -> fna.countLines() > 1 }
        .set { mask_out_ch }

    BUBBLE_CHAINS(gfa_ch, genomad_db_ch)
    BUBBLE_CHAINS.out.derep_fna_ch
        .filter { id, fna -> fna.countLines() > 1 }
        .set { collapsed_bubbles }

    CV_CONTIGS(mask_out_ch, checkv_db_ch)
    CV_BUBBLES(collapsed_bubbles, checkv_db_ch)

    cv_summary_ch = CV_CONTIGS.out.checkv_summary_ch.mix(CV_BUBBLES.out.checkv_summary_ch)
    cv_fna_ch = CV_CONTIGS.out.checkv_fna_ch.mix(CV_BUBBLES.out.checkv_fna_ch)
    cv_ch = cv_summary_ch.join(cv_fna_ch)

    FILTER_VIRAL_CONTIGS(cv_ch)
    FILTER_VIRAL_CONTIGS.out.passed_ch
        .filter { id, fna -> fna.countLines() > 1 }
        .set { prophages }

    emit:
    prophages

}