include { prep_database }          from '../modules/blast.nf'
include { extract_genes_database } from '../modules/blast.nf'
include { make_blast_database }    from '../modules/blast.nf'
include { run_self_blast }         from '../modules/blast.nf'
include { blastn }                 from '../modules/blast.nf'

workflow TYPING {

    take:
        ch_contigs
        ch_blastdb_fasta

    main:
        prep_database(ch_blastdb_fasta)
        extract_genes_database(prep_database.out)
        ch_blastdb = make_blast_database(extract_genes_database.out.db).first()

        // Self-hit scores are only needed for the blast score ratio
        if ('bsr' in params.blast_metrics_composite.split(',')) {
            ch_selfblast = run_self_blast(ch_blastdb)
        } else {
            ch_selfblast = Channel.fromPath('NO_FILE').first()
        }

        if (params.assemble) {
            blastn(ch_contigs.join(ch_contigs), ch_blastdb, ch_selfblast)
        } else {
            blastn(ch_contigs.combine(prep_database.out), ch_blastdb, ch_selfblast)
        }

    emit:
        main = blastn.out.main
        filter = blastn.out.filter
        provenance = blastn.out.provenance
}
