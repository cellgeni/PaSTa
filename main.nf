#!/usr/bin/env nextflow

include { DECODE_PEAKS_FROM_IMAGE_SERIES ; EXTRACT_AND_DECODE ; SIMPLE_PEAK_COUNTING ; REGISTER_AND_PEAK_COUNTING } from './workflows/main'


workflow {
    main:
    // Every workflow fills the outputs it produces; the rest stay empty
    spatialdata       = channel.empty()
    count_matrix      = channel.empty()
    cell_props        = channel.empty()
    segmentation      = channel.empty()
    peaks             = channel.empty()
    peak_profile      = channel.empty()
    decoded           = channel.empty()
    omero_cells       = channel.empty()
    omero_transcripts = channel.empty()
    vitessce_config   = channel.empty()

    if (params.workflow == "peak_counting_image_series") {
        REGISTER_AND_PEAK_COUNTING(
            channel.fromList(params.images),
            params.segmentation_method,
            params.chs_to_call_peaks,
        )
        spatialdata  = REGISTER_AND_PEAK_COUNTING.out.spatialdata
        count_matrix = REGISTER_AND_PEAK_COUNTING.out.count_matrix
        cell_props   = REGISTER_AND_PEAK_COUNTING.out.cell_props
        segmentation = REGISTER_AND_PEAK_COUNTING.out.segmentation
        peaks        = REGISTER_AND_PEAK_COUNTING.out.peaks
    }
    else if (params.workflow == "peak_counting_image_stack") {
        SIMPLE_PEAK_COUNTING(
            channel.fromList(params.image_stack),
            params.segmentation_method,
            params.chs_to_call_peaks,
        )
        spatialdata  = SIMPLE_PEAK_COUNTING.out.spatialdata
        count_matrix = SIMPLE_PEAK_COUNTING.out.count_matrix
        cell_props   = SIMPLE_PEAK_COUNTING.out.cell_props
        segmentation = SIMPLE_PEAK_COUNTING.out.segmentation
        peaks        = SIMPLE_PEAK_COUNTING.out.peaks
    }
    else if (params.workflow == "decoding_image_series") {
        DECODE_PEAKS_FROM_IMAGE_SERIES(
            channel.fromList(params.images),
            params.segmentation_method,
            params.chs_to_call_peaks,
            params.codebook,
            params.registration_method,
            params.ch_channel_names_json ? channel.fromList(params.ch_channel_names_json) : channel.empty(),
            params.importsegmentation,
            params.http_base_url,
        )
        spatialdata       = DECODE_PEAKS_FROM_IMAGE_SERIES.out.spatialdata
        count_matrix      = DECODE_PEAKS_FROM_IMAGE_SERIES.out.count_matrix
        cell_props        = DECODE_PEAKS_FROM_IMAGE_SERIES.out.cell_props
        segmentation      = DECODE_PEAKS_FROM_IMAGE_SERIES.out.segmentation
        peaks             = DECODE_PEAKS_FROM_IMAGE_SERIES.out.peaks
        peak_profile      = DECODE_PEAKS_FROM_IMAGE_SERIES.out.peak_profile
        decoded           = DECODE_PEAKS_FROM_IMAGE_SERIES.out.decoded
        omero_cells       = DECODE_PEAKS_FROM_IMAGE_SERIES.out.omero_cells
        omero_transcripts = DECODE_PEAKS_FROM_IMAGE_SERIES.out.omero_transcripts
        vitessce_config   = DECODE_PEAKS_FROM_IMAGE_SERIES.out.vitessce_config
    }
    else if (params.workflow == "decoding_image_stack") {
        image_stack = channel.fromList(params.image_stack)
        n_cycle = params.n_cycle_int
            ? channel.fromList(params.n_cycle_int)
            : image_stack.map { meta, _stack -> [meta, null] }
        EXTRACT_AND_DECODE(
            image_stack,
            params.segmentation_method,
            params.chs_to_call_peaks,
            params.codebook,
            n_cycle,
            params.importsegmentation,
            params.http_base_url,
        )
        spatialdata       = EXTRACT_AND_DECODE.out.spatialdata
        count_matrix      = EXTRACT_AND_DECODE.out.count_matrix
        cell_props        = EXTRACT_AND_DECODE.out.cell_props
        segmentation      = EXTRACT_AND_DECODE.out.segmentation
        peaks             = EXTRACT_AND_DECODE.out.peaks
        peak_profile      = EXTRACT_AND_DECODE.out.peak_profile
        decoded           = EXTRACT_AND_DECODE.out.decoded
        omero_cells       = EXTRACT_AND_DECODE.out.omero_cells
        omero_transcripts = EXTRACT_AND_DECODE.out.omero_transcripts
        vitessce_config   = EXTRACT_AND_DECODE.out.vitessce_config
    }
    else {
        error("Invalid workflow: '${params.workflow}'. Expected one of: decoding_image_series, decoding_image_stack, peak_counting_image_series, peak_counting_image_stack")
    }

    publish:
    spatialdata       = spatialdata
    count_matrix      = count_matrix
    cell_props        = cell_props
    segmentation      = segmentation
    peaks             = peaks
    peak_profile      = peak_profile
    decoded           = decoded
    omero_cells       = omero_cells
    omero_transcripts = omero_transcripts
    vitessce_config   = vitessce_config
}


// Published under outputDir (set to params.out_dir in nextflow.config)
output {
    spatialdata {
        path 'spatialdata'
    }
    count_matrix {
        path 'spatialdata'
    }
    cell_props {
        path 'spatialdata'
    }
    segmentation {
        path 'segmentation'
    }
    peaks {
        path 'peaks'
    }
    peak_profile {
        path 'peak_profiles'
    }
    decoded {
        path 'decoded'
    }
    omero_cells {
        path 'omero_tables'
    }
    omero_transcripts {
        path 'omero_tables'
    }
    vitessce_config {
        path 'vitessce'
    }
}
