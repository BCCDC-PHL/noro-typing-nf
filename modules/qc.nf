process fastqc {

    tag { sample_id }

    publishDir path: "${params.outdir}/qc/fastqc_html", pattern: "${sample_id}_R{1,2}*fastqc.html", mode: "copy"

    input:
    tuple val(sample_id), path(forward), path(reverse)

    output:
    tuple val(sample_id), path("${sample_id}_R{1,2}*_fastqc.html"), emit: html
    tuple val(sample_id), path("${sample_id}_R1*fastqc.zip"), path("${sample_id}_R2*fastqc.zip"), emit: zip
    tuple val(sample_id), path("${sample_id}_fastqc_provenance.yml"), emit: provenance

    script:
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_fastqc_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_fastqc_provenance.yml
    printf -- "    - tool_name: fastqc\\n"          >> ${sample_id}_fastqc_provenance.yml
    printf -- "      tool_version: \$(fastqc --version 2>&1 | sed -n '1 p')\\n" >> ${sample_id}_fastqc_provenance.yml

    fastqc --threads ${task.cpus} ${forward} ${reverse}
    """
}


process qualimap {

    tag { sample_id }

    errorStrategy 'ignore'

    publishDir path: "${params.outdir}/${sample_id}/${task.ext.workflow}/", pattern: "${sample_id}*pdf", mode: "copy"

    input:
    tuple val(sample_id), path(bam_file), path(bam_index)

    output:
    path("${sample_id}*pdf"), optional: true, emit: pdf
    tuple val(sample_id), path("${sample_id}*_provenance.yml"), emit: provenance

    script:
    def prov = [sample_id, task.ext.workflow, 'qualimap'].findAll().join('_') + '_provenance.yml'
    output_name = "${sample_id}_${task.ext.workflow}"
    """
    printf -- "- process_name: ${task.process}\\n" >> ${prov}
    printf -- "  tools:\\n"                         >> ${prov}
    printf -- "    - tool_name: qualimap\\n"        >> ${prov}
    printf -- "      tool_version: \$(qualimap --help 2>&1 | grep -o -m1 'v\\.[0-9][0-9.]*' | cut -c3-)\\n" >> ${prov}

    # Qualimap rejects a BAM with no mapped reads
    if [ \$(samtools view -c -F 4 ${bam_file}) -gt 0 ]; then
        qualimap bamqc -bam ${bam_file} -outfile ${sample_id}_qmap.pdf
        mv ${sample_id}*_stats/${sample_id}*pdf ./${output_name}_qmap.pdf
    fi
    """
}

process quast {

    publishDir path: "${params.outdir}/qc", pattern: "quast_plots/*pdf", mode: "copy"
    publishDir path: "${params.outdir}/qc", pattern: "*{pdf,tsv}", mode: "copy"

    input:
    path(contig_files)

    output:
    path("quast_plots/*pdf"), emit: plots
    path("quast_report.tsv"), emit: tsv
    path("quast_report.pdf"), emit: pdf

    script:
    """
    quast -o quast_results ${contig_files}
    mv quast_results/report.tsv quast_report.tsv
    mv quast_results/report.pdf quast_report.pdf
    mv quast_results/basic_stats/ ./quast_plots
    """
}

process custom_qc {

    tag { sample_id }

    errorStrategy 'ignore'

    publishDir "${params.outdir}/${sample_id}/${task.ext.workflow}", pattern: "${sample_id}*.csv", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bam_index), path(ref), path(consensus)

    output:
    path "${sample_id}.qc.csv", emit: csv
    path "${sample_id}*.png", emit: plot

    script:
    """
    qc.py --outfile ${sample_id}.qc.csv --sample ${sample_id} --ref ${ref} --bam ${bam} --consensus ${consensus} --min-depth ${params.consensus_min_depth}
    """
}

process make_typing_report {

    executor 'local'

    errorStrategy 'ignore'

    publishDir "${params.outdir}/", pattern: "*tsv", mode: "copy"

    input:
    path(sample_list)
    path(custom_qc_all)
    path(gblast_collected)
    path(pblast_collected)
    path(global_blast_collected)

    output:
    path("typing_report.tsv")       , emit: main
    path("typing_report_top*.tsv")  , optional: true, emit: top_n

    script:
    global_blast = params.blastn_global_database != 'NO_FILE' ? "--globalblast ${global_blast_collected}" : ''
    """
    typing_report.py \
    --sample-list ${sample_list} \
    --gblast ${gblast_collected} \
    --pblast ${pblast_collected} \
    $global_blast \
    --qc ${custom_qc_all} \
    --top-hits ${params.blast_top_hits} \
    --outpath typing_report.tsv
    """
}