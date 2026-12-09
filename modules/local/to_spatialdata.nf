process TO_SPATIALDATA {
    tag "${meta.id}"
    label 'process_medium'

    container "quay.io/cellgeni/spatialdata:0.9.0-spatialdata-io0.7.2"

    input:
    tuple val(meta), path(transcripts), path(cells), path(registered_image)

    output:
    tuple val(meta), path("${out_name}"), emit: spatialdata
    tuple val(meta), path("${prefix}_count_matrix.csv"), emit: count_matrix, optional: true
    tuple val(meta), path("${prefix}_cell_props.csv"), emit: cell_props, optional: true
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    out_name = "${prefix}.sdata"
    """
    export NUMBA_CACHE_DIR=/tmp/numba_cache
    python ${workflow.projectDir}/bin/to_spatialdata.py run \\
        --transcripts ${transcripts} \\
        --cells ${cells} \\
        --out_name ${out_name} \\
        --registered_image ${registered_image} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        to_spatialdata: \$(python ${workflow.projectDir}/bin/to_spatialdata.py version)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    out_name = "${prefix}.sdata"
    """
    mkdir -p ${out_name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        to_spatialdata: \$(python ${workflow.projectDir}/bin/to_spatialdata.py version)
    END_VERSIONS
    """
}
