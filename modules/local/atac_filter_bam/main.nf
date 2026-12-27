// Keep nuclear, properly paired, uniquely placed, non-duplicate fragments outside the blacklist
process ATAC_FILTER_BAM {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(bam), path(bai)
    path blacklist
    val mito_name
    val min_mapq

    output:
    tuple val(meta), path("${prefix}.bam"), path("${prefix}.bam.bai"), emit: bam
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.filtered"
    // 1804: read or mate unmapped, secondary, QC fail, duplicate. 1796: the same without the mate
    def flags = meta.single_end ? '-F 1796' : '-f 2 -F 1804'
    def drop_blacklist = blacklist ? "| samtools view -u -L ${blacklist} -U kept.bam -o /dev/null -" : '> kept.bam'
    def sort_memory = "${Math.max(256, (task.memory ? task.memory.mega : 4096).intdiv(task.cpus * 4) as int)}M"
    // One mate of a pair can fail a filter: fixmate then clears its proper pair flag, and the
    // second pass removes the read that is left alone
    def keep_pairs = meta.single_end
        ? "mv kept.bam ${prefix}.bam"
        : """samtools sort -n -@ ${task.cpus} -m ${sort_memory} -T name -u kept.bam \\
        | samtools fixmate -u - - \\
        | samtools view -u ${flags} - \\
        | samtools sort -@ ${task.cpus} -m ${sort_memory} -T coord -o ${prefix}.bam -
    rm kept.bam"""
    """
    set -o pipefail

    samtools view -u -@ ${task.cpus} ${flags} -q ${min_mapq} -e 'rname != "${mito_name}"' ${bam} \\
        ${drop_blacklist}

    ${keep_pairs}
    samtools index -@ ${task.cpus} ${prefix}.bam
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.filtered"
    """
    touch ${prefix}.bam ${prefix}.bam.bai
    """
}
