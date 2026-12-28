process LINK_PEAKS_TO_GENES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.8.3'
        : 'biocontainers/python:3.8.3'}"

    input:
    tuple val(meta), path(rna_results), path(atac_results), path(peaks)
    path gtf

    output:
    tuple val(meta), path("${prefix}.genes.tsv"), emit: genes
    tuple val(meta), path("${prefix}.peaks.tsv"), emit: peaks
    tuple val(meta), path("${prefix}.summary.tsv"), emit: summary
    tuple val(meta), path("${prefix}.*_mqc.tsv"), emit: multiqc
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    link_peaks_to_genes.py \\
        --gtf ${gtf} \\
        --peaks ${peaks} \\
        --rna ${rna_results} \\
        --atac ${atac_results} \\
        --target '${meta.target}' \\
        --reference '${meta.reference}' \\
        ${args} \\
        --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.genes.tsv ${prefix}.peaks.tsv ${prefix}.summary.tsv ${prefix}.promoter_mqc.tsv
    """
}
