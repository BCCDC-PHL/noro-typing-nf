// Runs the variant calling and consensus processes on one BAM. Used by test_variant_calling.py.
include { mpileup }           from '../modules/variant_calling.nf'
include { freebayes }         from '../modules/variant_calling.nf'
include { find_common_snps }  from '../modules/variant_calling.nf'
include { mask_low_coverage } from '../modules/consensus.nf'
include { make_consensus }    from '../modules/consensus.nf'

workflow {
    ch_bam = Channel.of(['sample', file(params.bam), file("${params.bam}.bai")])
    ch_ref = Channel.of(['sample', file(params.reference)])

    mpileup(ch_bam.join(ch_ref))
    freebayes(ch_bam.join(ch_ref))
    find_common_snps(freebayes.out.vcf.join(mpileup.out.vcf))
    mask_low_coverage(ch_bam)
    make_consensus(find_common_snps.out.vcf.join(ch_ref).join(mask_low_coverage.out.bed))
}
