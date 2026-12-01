include { qualimap }            from '../modules/qc.nf'
include { custom_qc }           from '../modules/qc.nf'
include { prep_database }       from '../modules/blast.nf'
include { make_blast_database } from '../modules/blast.nf'
include { blastn }              from '../modules/blast.nf'
include { map_reads }           from '../modules/mapping.nf'
include { sort_filter_sam }     from '../modules/mapping.nf'
include { get_coverage }        from '../modules/coverage.nf'
include { plot_coverage }       from '../modules/coverage.nf'
include { make_pileup }         from '../modules/coverage.nf'
include { mpileup }             from '../modules/variant_calling.nf'
include { freebayes }           from '../modules/variant_calling.nf'
include { find_common_snps }    from '../modules/variant_calling.nf'
include { mask_low_coverage }   from '../modules/consensus.nf'
include { make_consensus }      from '../modules/consensus.nf'

workflow GLOBAL_ANALYSIS {

    take:
        ch_fastqs
        ch_contigs
        ch_blastn_global_db

    main:
        prep_database(ch_blastn_global_db)
        ch_blastn_global_database = make_blast_database(prep_database.out).first()

        if (params.assemble) {
            blastn(ch_contigs.combine(ch_contigs), ch_blastn_global_database, Channel.fromPath('NO_FILE').first())
        } else {
            blastn(ch_contigs.combine(prep_database.out), ch_blastn_global_database, Channel.fromPath('NO_FILE').first())
        }

        blast_collect = blastn.out.filter.collectFile(name: "${params.outdir}/global_types_collect.tsv", keepHeader: true, skip: 1)

        // Single-reference mapping to the best full-length hit
        map_reads(ch_fastqs.join(blastn.out.ref))
        sort_filter_sam(map_reads.out.sam)

        ch_reference = blastn.out.ref
        ch_bamfile = sort_filter_sam.out.bam

        get_coverage(ch_bamfile)
        plot_coverage(get_coverage.out.main)
        make_pileup(ch_reference.join(ch_bamfile))
        qualimap(ch_bamfile)

        freebayes(ch_bamfile.join(ch_reference))
        mpileup(ch_bamfile.join(ch_reference))
        find_common_snps(freebayes.out.vcf.join(mpileup.out.vcf))

        mask_low_coverage(ch_bamfile)
        make_consensus(find_common_snps.out.vcf.join(ch_reference).join(mask_low_coverage.out.bed))

        custom_qc(ch_bamfile.join(ch_reference).join(make_consensus.out.consensus))
        ch_qc_all = custom_qc.out.csv.collectFile(name: "${params.outdir}/qc/global_qc_all.csv", keepHeader: true, skip: 1)

        ch_provenance = blastn.out.provenance
        ch_provenance = ch_provenance.mix(map_reads.out.provenance)
        ch_provenance = ch_provenance.mix(sort_filter_sam.out.provenance)
        ch_provenance = ch_provenance.mix(qualimap.out.provenance)
        ch_provenance = ch_provenance.mix(mpileup.out.provenance)
        ch_provenance = ch_provenance.mix(freebayes.out.provenance)
        ch_provenance = ch_provenance.mix(find_common_snps.out.provenance)
        ch_provenance = ch_provenance.mix(mask_low_coverage.out.provenance)
        ch_provenance = ch_provenance.mix(make_consensus.out.provenance)

    emit:
        blast_collect = blast_collect
        provenance = ch_provenance
}
