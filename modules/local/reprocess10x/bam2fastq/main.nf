process REPROCESS10X_BAM2FASTQ {
    tag "Converting .bam file to .fastq for $meta.id"
    label 'process_high'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/cellgeni/reprocess_10x:latest':
        'quay.io/cellgeni/reprocess_10x:latest' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("fastqs/*"), emit: fastq
    path "versions.yml"           , emit: versions

    script:
    """
    # Convert the BAM file to FASTQ using bamtofastq
    source bam_to_10x_fastq_gz.sh
    bam2fastq ${meta.id} ${task.cpus}

    # Rename the FASTQ files after the run, not the sample: RENAME10XSAMPLE stages all of a
    # sample's runs in one directory, so two BAMs on the same lane must not share names (#41)
    rename_fastqs.sh ${meta.id} ${meta.id} fastqs

    bamtofastq_version=\$(grep bamtofastq /versions.txt | cut -d ':' -f 2)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bamtofastq: \$bamtofastq_version
    END_VERSIONS
    """

    stub:
    """
    mkdir -p fastqs
    touch fastqs/${meta.id}_S1_L001_R1_001.fastq.gz
    touch fastqs/${meta.id}_S1_L001_R2_001.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bamtofastq: stub
    END_VERSIONS
    """
}
