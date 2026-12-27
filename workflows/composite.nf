include { qualimap }           from '../modules/qc.nf'
include { custom_qc }          from '../modules/qc.nf'
include { combine_references } from '../modules/blast.nf'
include { map_reads }          from '../modules/mapping.nf'
include { sort_filter_sam }    from '../modules/mapping.nf'
include { merge_fasta_bam }    from '../modules/mapping.nf'
include { get_coverage }       from '../modules/coverage.nf'
include { plot_coverage }      from '../modules/coverage.nf'
include { make_pileup }        from '../modules/coverage.nf'
include { mpileup }            from '../modules/variant_calling.nf'
include { freebayes }          from '../modules/variant_calling.nf'
include { find_common_snps }   from '../modules/variant_calling.nf'
include { mask_low_coverage }  from '../modules/consensus.nf'
include { make_consensus }     from '../modules/consensus.nf'
include { TYPING as G_TYPING } from './typing.nf'
include { TYPING as P_TYPING } from './typing.nf'

workflow COMPOSITE_ANALYSIS {

    take:
        ch_fastq
        ch_contigs
        ch_blastn_gtype_database
        ch_blastn_ptype_database

    main:
        G_TYPING(ch_contigs, ch_blastn_gtype_database)
        P_TYPING(ch_contigs, ch_blastn_ptype_database)

        gblast_collect = G_TYPING.out.filter.collectFile(name: "${params.outdir}/composite_gtypes_collect.tsv", keepHeader: true, skip: 1)
        pblast_collect = P_TYPING.out.filter.collectFile(name: "${params.outdir}/composite_ptypes_collect.tsv", keepHeader: true, skip: 1)

        // Join the best G-type and P-type references, map to both competitively,
        // then align and merge them into one reference where each position follows the deeper
        // one, and map to that
        combine_references(G_TYPING.out.main.join(P_TYPING.out.main))
        map_reads(ch_fastq.join(combine_references.out))
        sort_filter_sam(map_reads.out.sam)
        merge_fasta_bam(ch_fastq.join(combine_references.out).join(sort_filter_sam.out.bam))

        ch_best_reference = merge_fasta_bam.out.ref
        ch_bamfile = merge_fasta_bam.out.bam

        get_coverage(ch_bamfile)
        plot_coverage(get_coverage.out.main)
        make_pileup(ch_best_reference.join(ch_bamfile))
        qualimap(ch_bamfile)

        mpileup(ch_bamfile.join(ch_best_reference))
        freebayes(ch_bamfile.join(ch_best_reference))
        find_common_snps(freebayes.out.vcf.join(mpileup.out.vcf))

        mask_low_coverage(ch_bamfile)
        make_consensus(find_common_snps.out.vcf.join(ch_best_reference).join(mask_low_coverage.out.bed))

        custom_qc(ch_bamfile.join(ch_best_reference).join(make_consensus.out.consensus))
        ch_qc_all = custom_qc.out.csv.collectFile(name: "${params.outdir}/qc/composite_qc_all.csv", keepHeader: true, skip: 1)

        ch_provenance = G_TYPING.out.provenance
        ch_provenance = ch_provenance.mix(P_TYPING.out.provenance)
        ch_provenance = ch_provenance.mix(map_reads.out.provenance)
        ch_provenance = ch_provenance.mix(sort_filter_sam.out.provenance)
        ch_provenance = ch_provenance.mix(qualimap.out.provenance)
        ch_provenance = ch_provenance.mix(mpileup.out.provenance)
        ch_provenance = ch_provenance.mix(freebayes.out.provenance)
        ch_provenance = ch_provenance.mix(find_common_snps.out.provenance)
        ch_provenance = ch_provenance.mix(mask_low_coverage.out.provenance)
        ch_provenance = ch_provenance.mix(make_consensus.out.provenance)

    emit:
        qc_all = ch_qc_all
        gblast_collect = gblast_collect
        pblast_collect = pblast_collect
        provenance = ch_provenance
}
