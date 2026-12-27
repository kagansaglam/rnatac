process CONSENSUS_PEAKS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.8.3'
        : 'biocontainers/python:3.8.3'}"

    input:
    tuple val(meta), val(samples), val(conditions), path(peaks)
    val min_replicates

    output:
    tuple val(meta), path("${prefix}.bed"), emit: bed
    tuple val(meta), path("${prefix}.saf"), emit: saf
    tuple val(meta), path("${prefix}.support.tsv"), emit: support
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def inputs = [samples, conditions, peaks instanceof List ? peaks : [peaks]]
        .transpose()
        .collect { sample, condition, peak -> "'${sample}' '${condition}' '${peak}'" }
        .join(' ')
    """
    printf '%s\\t%s\\t%s\\n' ${inputs} > peak_files.tsv
    consensus_peaks.py peak_files.tsv --min-replicates ${min_replicates} --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bed ${prefix}.saf ${prefix}.support.tsv
    """
}
