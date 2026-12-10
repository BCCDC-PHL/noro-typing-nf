process mask_low_coverage {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/${task.ext.workflow}", pattern: "${sample_id}*.bed", mode: 'copy'

    input:
    tuple val(sample_id), path(bamfile), path(bam_index)

    output:
    tuple val(sample_id), path("${output_name}_low_coverage.bed"), emit: bed
    tuple val(sample_id), path("${sample_id}*_provenance.yml"), emit: provenance

    script:
    def prov = [sample_id, task.ext.workflow, 'bedtools'].findAll().join('_') + '_provenance.yml'
    output_name = "${sample_id}_${task.ext.workflow}"
    """
    printf -- "- process_name: ${task.process}\\n" >> ${prov}
    printf -- "  tools:\\n"                         >> ${prov}
    printf -- "    - tool_name: samtools\\n"        >> ${prov}
    printf -- "      tool_version: \$(samtools --version 2>&1 | head -n1 | cut -d' ' -f2)\\n" >> ${prov}
    printf -- "    - tool_name: bedtools\\n"        >> ${prov}
    printf -- "      tool_version: \$(bedtools --version 2>&1 | cut -d' ' -f2)\\n" >> ${prov}
    printf -- "      parameters:\\n"                >> ${prov}
    printf -- "        - parameter: consensus_min_depth\\n" >> ${prov}
    printf -- "          value: ${params.consensus_min_depth}\\n" >> ${prov}

    # -J counts reads with a deletion at a position, so called deletions are not masked out
    samtools depth -a -J ${bamfile} \
    | awk -v OFS='\\t' '\$3 < ${params.consensus_min_depth} {print \$1, \$2 - 1, \$2, \$3}' \
    | bedtools merge -c 4 -o min > ${output_name}_low_coverage.bed
    """
}

process make_consensus {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/${task.ext.workflow}", pattern: "${sample_id}*consensus.fasta", mode: 'copy'

    input:
    tuple val(sample_id), path(common_vcf), path(vcf_index), path(reference), path(mask_file)

    output:
    tuple val(sample_id), path("${output_name}*consensus.fasta"), emit: consensus
    tuple val(sample_id), path("${sample_id}*_provenance.yml"), emit: provenance

    script:
    def prov = [sample_id, task.ext.workflow, 'consensus'].findAll().join('_') + '_provenance.yml'
    output_name = "${sample_id}_${task.ext.workflow}"
    """
    printf -- "- process_name: ${task.process}\\n" >> ${prov}
    printf -- "  tools:\\n"                         >> ${prov}
    printf -- "    - tool_name: bcftools\\n"        >> ${prov}
    printf -- "      tool_version: \$(bcftools --version 2>&1 | head -n1 | cut -d' ' -f2)\\n" >> ${prov}

    bcftools consensus -m ${mask_file} -f ${reference} ${common_vcf} > ${output_name}_consensus.fasta
    """
}