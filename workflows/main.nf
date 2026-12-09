#!/usr/bin/env nextflow

include { MICRO_ALIGNER_REGISTRATION                         } from '../subworkflows/sanger-cellgeni/microaligner_registration/main'
include { VALIS_REGISTRATION                                 } from '../subworkflows/sanger-cellgeni/valis_registration/main'
include { TILED_SEGMENTATION                                 } from '../subworkflows/sanger-cellgeni/tiled_segmentation/main'
include { TILED_SPOTIFLOW                                    } from '../subworkflows/sanger-cellgeni/tiled_spotiflow/main'
include { IMAGING_EXTRACTPEAKPROFILE as EXTRACT_PEAK_PROFILE } from '../modules/sanger-cellgeni/imaging/extractpeakprofile/main'
include { POSTCODE_PREPROCESS                                } from '../modules/sanger-cellgeni/postcode/preprocess/main'
include { POSTCODE_DECODE                                    } from '../modules/sanger-cellgeni/postcode/decode/main'
include { POSTCODE_POSTPROCESS                               } from '../modules/sanger-cellgeni/postcode/postprocess/main'
include { TO_SPATIALDATA                                     } from '../modules/local/to_spatialdata'
include { SPATIALDATA_EXPORTOMEROTABLE                       } from '../modules/sanger-cellgeni/spatialdata/exportomerotable/main'
include { OMERO_IMPORTSEGMENTATION                           } from '../modules/sanger-cellgeni/omero/importsegmentation/main'
include { SPATIAL_GENERATEVITESSCECONFIG                     } from '../modules/sanger-cellgeni/spatial/generatevitessceconfig/main'


/*
 * Peak counting (no decoding) from one image per sample:
 * segmentation + Spotiflow peak calling -> SpatialData
 */
workflow SIMPLE_PEAK_COUNTING {
    take:
    images              // channel: [ val(meta), path(image) ]
    segmentation_method // string: CELLPOSE, STARDIST, INSTANSEG or DEEPCELL
    chs_to_call_peaks   // list: channel indexes for peak calling

    main:
    TILED_SEGMENTATION(images, segmentation_method)
    TILED_SPOTIFLOW(images, channel.fromList(asList(chs_to_call_peaks)))
    TO_SPATIALDATA(
        TILED_SPOTIFLOW.out.spots_csv
            .combine(TILED_SEGMENTATION.out.geojson, by: 0)
            .combine(images, by: 0)
    )

    emit:
    spatialdata  = TO_SPATIALDATA.out.spatialdata    // channel: [ val(meta), path(sdata) ]
    count_matrix = TO_SPATIALDATA.out.count_matrix   // channel: [ val(meta), path(csv) ]
    cell_props   = TO_SPATIALDATA.out.cell_props     // channel: [ val(meta), path(csv) ]
    segmentation = TILED_SEGMENTATION.out.geojson    // channel: [ val(meta), path(geojson) ]
    peaks        = TILED_SPOTIFLOW.out.spots_csv     // channel: [ val(meta), path(csv) ]
}


/*
 * Peak counting from per-cycle images: samples with more than one image are
 * registered with MicroAligner first; a single image is used as it is
 */
workflow REGISTER_AND_PEAK_COUNTING {
    take:
    images              // channel: [ val(meta), [ path(image), ... ] ]
    segmentation_method // string
    chs_to_call_peaks   // list

    main:
    by_n_images = images
        .map { meta, imgs -> [meta, asList(imgs)] }
        .branch { _meta, imgs ->
            multi: imgs.size() > 1
            single: true
        }
    MICRO_ALIGNER_REGISTRATION(by_n_images.multi)
    single_images = by_n_images.single.map { meta, imgs -> [meta, imgs[0]] }

    SIMPLE_PEAK_COUNTING(
        MICRO_ALIGNER_REGISTRATION.out.image.mix(single_images),
        segmentation_method,
        chs_to_call_peaks,
    )

    emit:
    spatialdata  = SIMPLE_PEAK_COUNTING.out.spatialdata
    count_matrix = SIMPLE_PEAK_COUNTING.out.count_matrix
    cell_props   = SIMPLE_PEAK_COUNTING.out.cell_props
    segmentation = SIMPLE_PEAK_COUNTING.out.segmentation
    peaks        = SIMPLE_PEAK_COUNTING.out.peaks
}


/*
 * Decoding from one multi-cycle stack per sample:
 * segmentation + peak calling -> peak profiles -> PoSTcode -> SpatialData,
 * plus OMERO tables (and optional import) and a Vitessce config
 */
workflow EXTRACT_AND_DECODE {
    take:
    image_stack         // channel: [ val(meta), path(image_stack) ]
    segmentation_method // string
    chs_to_call_peaks   // list
    coding_references   // list: [ [ meta, codebook, readouts ], ... ]
    n_cycle             // channel: [ val(meta), val(n_cycle) ]
    importsegmentation  // list or null: [ [ meta, image_id, host, table_name, roi_name, out_dir ], ... ]
    http_base_url       // string: base URL the SpatialData is served from

    main:
    TILED_SEGMENTATION(image_stack, segmentation_method)
    TILED_SPOTIFLOW(image_stack, channel.fromList(asList(chs_to_call_peaks)))

    // Decoding
    peak_profile_and_locations = EXTRACT_PEAK_PROFILE(image_stack.join(TILED_SPOTIFLOW.out.spots_csv)).peak_profile
    peak_profile = peak_profile_and_locations.map { meta, profile, _locations -> [meta, profile] }
    peak_locations = peak_profile_and_locations.map { meta, _profile, locations -> [meta, locations] }
    codebook = channel.fromList(coding_references)
        .map { meta, codebook_file, readouts ->
            [
                meta,
                file(codebook_file, checkIfExists: true, type: 'file'),
                file(readouts, checkIfExists: false, type: 'file'),
            ]
        }
    // PoSTcode: reformat profile + codebook, train the model, then assign spots
    for_decoding = POSTCODE_PREPROCESS(peak_profile.join(codebook).join(n_cycle)).for_decoding
    model_params = POSTCODE_DECODE(for_decoding.join(peak_locations)).model_params_and_losses
    decoded = POSTCODE_POSTPROCESS(model_params.join(peak_locations)).decoded_profile

    // Construct the SpatialData object
    TO_SPATIALDATA(
        decoded
            .combine(TILED_SEGMENTATION.out.geojson, by: 0)
            .combine(image_stack, by: 0)
    )
    omero_tables = SPATIALDATA_EXPORTOMEROTABLE(TO_SPATIALDATA.out.spatialdata)

    if (importsegmentation) {
        omero_targets = channel.fromList(importsegmentation)
        cells_to_import = omero_tables.cells_csv
            .combine(omero_targets, by: 0)
            .filter { _meta, _csv, image_id, host, table_name, roi_name, out_dir ->
                [image_id, host, table_name, roi_name, out_dir].every { it -> it != null && it.toString().trim() }
            }
            .map { meta, csv, image_id, host, table_name, roi_name, out_dir ->
                [meta, csv, image_id, host, table_name + "_" + segmentation_method, roi_name + "_" + segmentation_method, out_dir]
            }
        transcripts_to_import = omero_tables.transcripts_csv
            .combine(omero_targets, by: 0)
            .filter { _meta, _csv, image_id, host, table_name, roi_name, out_dir ->
                [image_id, host, table_name, roi_name, out_dir].every { it -> it != null && it.toString().trim() }
            }
            .map { meta, csv, image_id, host, table_name, roi_name, out_dir ->
                [meta, csv, image_id, host, table_name + "_transcripts", roi_name + "_transcripts", out_dir]
            }
        OMERO_IMPORTSEGMENTATION(cells_to_import.mix(transcripts_to_import))
    }

    base_url = (http_base_url ?: "http://webatlas.cog.sanger.ac.uk/s3").toString().replaceAll('/+$', '')
    vitessce_config = SPATIAL_GENERATEVITESSCECONFIG(
        TO_SPATIALDATA.out.spatialdata.map { meta, sdata ->
            [meta, sdata, "raw_image", "cell_labels", "table", "${base_url}/${sdata.name}"]
        }
    ).vitessce_config

    emit:
    spatialdata       = TO_SPATIALDATA.out.spatialdata  // channel: [ val(meta), path(sdata) ]
    count_matrix      = TO_SPATIALDATA.out.count_matrix // channel: [ val(meta), path(csv) ]
    cell_props        = TO_SPATIALDATA.out.cell_props   // channel: [ val(meta), path(csv) ]
    segmentation      = TILED_SEGMENTATION.out.geojson  // channel: [ val(meta), path(geojson) ]
    peaks             = TILED_SPOTIFLOW.out.spots_csv   // channel: [ val(meta), path(csv) ]
    peak_profile      = peak_profile_and_locations      // channel: [ val(meta), path(npy), path(csv) ]
    decoded           = decoded                         // channel: [ val(meta), path(csv) ]
    omero_cells       = omero_tables.cells_csv          // channel: [ val(meta), path(csv) ]
    omero_transcripts = omero_tables.transcripts_csv    // channel: [ val(meta), path(csv) ]
    vitessce_config   = vitessce_config                 // channel: [ val(meta), path(json) ]
}


/*
 * Decoding from per-cycle images: register (MicroAligner or VALIS), then decode
 */
workflow DECODE_PEAKS_FROM_IMAGE_SERIES {
    take:
    images                // channel: [ val(meta), [ path(image), ... ] ]
    segmentation_method   // string
    chs_to_call_peaks     // list
    coding_references     // list
    registration_method   // string: microaligner or valis
    ch_channel_names_json // channel: [ val(meta), path(json) ], may be empty
    importsegmentation    // list or null
    http_base_url         // string

    main:
    n_cycle = images.map { meta, imgs -> [meta, asList(imgs).size()] }

    if (registration_method.toLowerCase() == "valis") {
        // Channel names are optional: samples without a JSON get [] so VALIS_MERGE still runs.
        // join emits [meta, imgs, json], [meta, imgs, null] or (empty right side) [meta, imgs];
        // JSONs for samples without images come out as [meta, null, json] and are dropped
        channel_names = images
            .join(ch_channel_names_json, remainder: true)
            .filter { it -> it[1] != null }
            .map { it -> [it[0], it.size() > 2 && it[2] ? file(it[2], checkIfExists: true) : []] }
        VALIS_REGISTRATION(images, channel_names)
        registered_images = VALIS_REGISTRATION.out.merged
    }
    else {
        MICRO_ALIGNER_REGISTRATION(images)
        registered_images = MICRO_ALIGNER_REGISTRATION.out.image
    }

    EXTRACT_AND_DECODE(
        registered_images,
        segmentation_method,
        chs_to_call_peaks,
        coding_references,
        n_cycle,
        importsegmentation,
        http_base_url,
    )

    emit:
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


// A single value given where a list is expected (e.g. `chs_to_call_peaks: 1`) becomes a one-item list
def asList(x) {
    return x instanceof List ? x : [x]
}
