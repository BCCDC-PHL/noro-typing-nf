#!/usr/bin/env nextflow

/*
 *   noro-typing-nf
 *   --------------
 *   Genotype and P-type norovirus from Illumina reads by BLASTn against VP1 and
 *   RdRp databases, then build a consensus genome from competitive mapping to
 *   the best G-type and P-type references.
 */

nextflow.enable.dsl = 2

include { hash_files }                from './modules/prep.nf'
include { fastp }                     from './modules/prep.nf'
include { cutadapt }                  from './modules/prep.nf'
include { kraken2 }                   from './modules/prep.nf'
include { filter_reads_kraken2 }      from './modules/prep.nf'
include { make_union_database }       from './modules/prep.nf'
include { build_composite_reference } from './modules/prep.nf'
include { dehost_fastq }              from './modules/prep.nf'
include { fastqc }                    from './modules/qc.nf'
include { quast }                     from './modules/qc.nf'
include { make_typing_report }        from './modules/qc.nf'
include { assembly }                  from './modules/assembly.nf'
include { multiqc }                   from './modules/multiqc.nf'
include { pipeline_provenance }       from './modules/provenance.nf'
include { collect_provenance }        from './modules/provenance.nf'
include { COMPOSITE_ANALYSIS }        from './workflows/composite.nf'
include { GLOBAL_ANALYSIS }           from './workflows/global.nf'

log.info """
  Norovirus Typing Pipeline
  ===================================
  projectDir        : ${projectDir}
  launchDir         : ${launchDir}
  fastqInputDir     : ${params.fastq_input}
  samplesheet       : ${params.samplesheet_input}
  gtype database    : ${params.blastn_gtype_database}
  ptype database    : ${params.blastn_ptype_database}
  global database   : ${params.blastn_global_database}
  kraken2 database  : ${params.kraken2_database}
  pipeline_cache    : ${params.pipeline_cache}
  outdir            : ${params.outdir}
  pipeline run name : ${workflow.runName}
  pipeline version  : ${workflow.manifest.version}
  run_name          : ${params.run_name}
  user              : ${workflow.userName}
  Git repository    : ${workflow.repository}
  git commit id     : ${workflow.commitId}
  branch            : ${workflow.revision}
""".stripIndent()


workflow {

    if (params.fastq_input == 'NO_FILE' && params.samplesheet_input == 'NO_FILE') {
        error "ERROR: Missing required inputs. One of '--fastq_input' or '--samplesheet_input' must be provided."
    }
    for (required in ['human_reference_fasta', 'blastn_gtype_database', 'blastn_ptype_database']) {
        if (params[required] == 'NO_FILE') {
            error "ERROR: Missing required input '--${required}'."
        }
    }
    if (params.k2_read_filter && params.kraken2_database == 'NO_FILE') {
        error "ERROR: '--k2_read_filter' needs '--kraken2_database'."
    }
    if ('bsr' in params.blast_metrics_global.split(',')) {
        error "ERROR: '--blast_metrics_global' cannot include bsr (blast score ratio)."
    }

    ch_workflow_metadata = Channel.value([
        workflow.sessionId,
        workflow.runName,
        workflow.manifest.name,
        workflow.manifest.version,
        workflow.start,
    ])

    ch_pipeline_provenance = pipeline_provenance(ch_workflow_metadata)

    // A samplesheet (columns ID, R1, R2) wins when given; otherwise discover FASTQ pairs under --fastq_input.
    if (params.samplesheet_input != 'NO_FILE') {
        ch_fastq_input = Channel.fromPath(params.samplesheet_input, checkIfExists: true)
            .splitCsv(header: true)
            .map{ it -> [it['ID'], file(it['R1'], checkIfExists: true), file(it['R2'], checkIfExists: true)] }
    } else {
        ch_fastq_input = Channel.fromFilePairs( params.fastq_search_path, flat: true )
            .map{ it -> [it[0].split('_')[0], it[1], it[2]] }
            .unique{ it -> it[0] }
            .ifEmpty{ error "ERROR: No FASTQ pairs found in '${params.fastq_input}'." }
    }

    ch_human_ref = Channel.fromPath(params.human_reference_fasta, checkIfExists: true)
    ch_blastn_gtype_database = Channel.fromPath(params.blastn_gtype_database, checkIfExists: true)
    ch_blastn_ptype_database = Channel.fromPath(params.blastn_ptype_database, checkIfExists: true)

    main:

    hash_files(ch_fastq_input.map{ it -> [it[0], [it[1], it[2]]] }.combine(Channel.of("fastq_input")))

    ch_sample_list = ch_fastq_input.map{ it -> it[0] }.collectFile(name: "${params.outdir}/sample-list.txt", newLine: true)

    // Read trimming and QC
    fastp(ch_fastq_input)
    cutadapt(fastp.out.trimmed_reads)
    fastqc(fastp.out.trimmed_reads)

    // Optional Kraken2 classification, and optional filtering to norovirus reads
    ch_reads = fastp.out.trimmed_reads
    ch_kraken2_report = Channel.empty()
    ch_kraken2_provenance = Channel.empty()
    if (params.kraken2_database != 'NO_FILE') {
        kraken2(fastp.out.trimmed_reads)
        ch_kraken2_report = kraken2.out.report
        ch_kraken2_provenance = kraken2.out.provenance
        if (params.k2_read_filter) {
            filter_reads_kraken2(fastp.out.trimmed_reads.join(kraken2.out.main))
            ch_reads = filter_reads_kraken2.out.fastq
        }
    }

    // Dehosting: competitive mapping to the human reference plus every typing database sequence
    make_union_database(ch_blastn_gtype_database, ch_blastn_ptype_database)
    build_composite_reference(ch_human_ref.combine(make_union_database.out.fasta))
    dehost_fastq(
        ch_reads,
        make_union_database.out.headers.first(),
        build_composite_reference.out.first()
    )

    // Assembly and assembly QC
    assembly(dehost_fastq.out.fastq)
    quast(assembly.out.contigs.map{ it -> it[1] }.collect())

    // Composite workflow: G-type and P-type references found separately, mapped to competitively
    COMPOSITE_ANALYSIS(dehost_fastq.out.fastq, assembly.out.contigs, ch_blastn_gtype_database, ch_blastn_ptype_database)

    // Global workflow: one full-length reference from a separate database
    if (params.blastn_global_database != 'NO_FILE') {
        ch_blastn_global_database = Channel.fromPath(params.blastn_global_database, checkIfExists: true)
        GLOBAL_ANALYSIS(dehost_fastq.out.fastq, assembly.out.contigs, ch_blastn_global_database)
        ch_global_analysis = GLOBAL_ANALYSIS.out.blast_collect
        ch_global_provenance = GLOBAL_ANALYSIS.out.provenance
    } else {
        ch_global_analysis = Channel.fromPath('NO_FILE').first()
        ch_global_provenance = Channel.empty()
    }

    make_typing_report(
        ch_sample_list,
        COMPOSITE_ANALYSIS.out.qc_all,
        COMPOSITE_ANALYSIS.out.gblast_collect,
        COMPOSITE_ANALYSIS.out.pblast_collect,
        ch_global_analysis
    )

    ch_multiqc_inputs = Channel.empty()
    ch_multiqc_inputs = ch_multiqc_inputs.mix(fastp.out.json.map{ it -> it[1] })
    ch_multiqc_inputs = ch_multiqc_inputs.mix(fastqc.out.zip.map{ it -> [it[1], it[2]] }.collect())
    ch_multiqc_inputs = ch_multiqc_inputs.mix(cutadapt.out.log)
    ch_multiqc_inputs = ch_multiqc_inputs.mix(ch_kraken2_report)
    ch_multiqc_inputs = ch_multiqc_inputs.mix(quast.out.tsv)
    multiqc(ch_multiqc_inputs.collect().ifEmpty([]))

    ch_provenance = hash_files.out.provenance
    ch_provenance = ch_provenance.mix(fastp.out.provenance)
    ch_provenance = ch_provenance.mix(cutadapt.out.provenance)
    ch_provenance = ch_provenance.mix(fastqc.out.provenance)
    ch_provenance = ch_provenance.mix(ch_kraken2_provenance)
    ch_provenance = ch_provenance.mix(dehost_fastq.out.provenance)
    ch_provenance = ch_provenance.mix(assembly.out.provenance)
    ch_provenance = ch_provenance.mix(COMPOSITE_ANALYSIS.out.provenance)
    ch_provenance = ch_provenance.mix(ch_global_provenance)

    // mix + groupTuple rather than a join chain: errorStrategy 'ignore' on blastn, assembly and
    // mapping means a join would drop a failed sample's whole record. Shape: [sample_id, [files]]
    ch_provenance = ch_provenance.groupTuple()
        .combine(ch_pipeline_provenance)
        .map{ it -> [it[0], [it[2]] + it[1].sort{ f -> f.name }] }

    collect_provenance(ch_provenance)
}
