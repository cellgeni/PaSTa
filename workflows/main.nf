#!/usr/bin/env/ nextflow

include { REGISTER_AS_SPATIALDATA                            } from '../subworkflows/local/registration'
include { MICRO_ALIGNER_REGISTRATION                         } from '../subworkflows/sanger-cellgeni/microaligner_registration/main'
include { TILED_SEGMENTATION                                 } from '../subworkflows/sanger-cellgeni/tiled_segmentation/main'
include { TILED_SPOTIFLOW                                    } from '../subworkflows/sanger-cellgeni/tiled_spotiflow/main'
include { IMAGING_EXTRACTPEAKPROFILE as EXTRACT_PEAK_PROFILE } from '../modules/sanger-cellgeni/imaging/extractpeakprofile/main'
include { POSTCODE_PREPROCESS                                } from '../modules/sanger-cellgeni/postcode/preprocess/main'
include { POSTCODE_DECODE                                    } from '../modules/sanger-cellgeni/postcode/decode/main'
include { POSTCODE_POSTPROCESS                               } from '../modules/sanger-cellgeni/postcode/postprocess/main'
include { TO_SPATIALDATA                                     } from '../modules/local/to_spatialdata'
include { SPATIAL_GENERATEVITESSCECONFIG                     } from '../modules/sanger-cellgeni/spatial/generatevitessceconfig/main'
include { SPATIALDATA_EXPORTOMEROTABLE                       } from '../modules/sanger-cellgeni/spatialdata/exportomerotable/main'
include { OMERO_IMPORTSEGMENTATION                           } from '../modules/sanger-cellgeni/omero/importsegmentation/main'
include { VALIS_REGISTRATION                                 } from '../subworkflows/sanger-cellgeni/valis_registration/main'


workflow DECODE_PEAKS_FROM_IMAGE_SERIES {
    take:
    images
    segmentation_method
    chs_to_call_peaks
    coding_references
    registration_method
    ch_channel_names_json

    main:
    n_cycle = images.map { it ->
        [it[0], it[1].size()]
    }
    if (registration_method.toLowerCase() == "valis") {
        // Channel names are optional: samples without a JSON get [] so VALIS_MERGE still runs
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
    )

    emit:
    spatialdata = EXTRACT_AND_DECODE.out.spatialdata // channel: [ val(meta), [ spatialdata ] ]
}

workflow SIMPLE_PEAK_COUNTING {
    take:
    image_stack

    main:
    TILED_SEGMENTATION(image_stack, params.segmentation_method)
    TILED_SPOTIFLOW(image_stack, params.chs_to_call_peaks)
    TO_SPATIALDATA(
        TILED_SPOTIFLOW.out.spots_csv.combine(TILED_SEGMENTATION.out.geojson, by: 0).combine(image_stack, by: 0)
    )

    emit:
    spatialdata = TO_SPATIALDATA.out.spatialdata // channel: [ val(meta), [ spatialdata ] ]
}

workflow REGISTER_AND_PEAK_COUNTING {
    take:
    images

    main:
    // Register samples with several cycle images; a single image needs no registration
    by_n_images = images
        .map { meta, imgs -> [meta, imgs instanceof List ? imgs : [imgs]] }
        .branch { _meta, imgs ->
            multi: imgs.size() > 1
            single: true
        }
    MICRO_ALIGNER_REGISTRATION(by_n_images.multi)
    SIMPLE_PEAK_COUNTING(
        MICRO_ALIGNER_REGISTRATION.out.image.mix(
            by_n_images.single.map { meta, imgs -> [meta, imgs[0]] }
        )
    )

    emit:
    spatialdata = SIMPLE_PEAK_COUNTING.out.spatialdata // channel: [ val(meta), [ spatialdata ] ]
}

workflow EXTRACT_AND_DECODE {
    take:
    image_stack
    segmentation_method
    chs_to_call_peaks
    coding_references
    n_cycle

    main:
    TILED_SEGMENTATION(image_stack, segmentation_method)
    TILED_SPOTIFLOW(image_stack, channel.from(chs_to_call_peaks))
    // Run the decoding
    EXTRACT_PEAK_PROFILE(image_stack.join(TILED_SPOTIFLOW.out.spots_csv))
    codebook = channel.from(coding_references)
        .map { meta, codebook, readouts ->
            [
                meta,
                file(codebook, checkIfExists: true, type: 'file'),
                file(readouts, checkIfExists: false, type: 'file'),
            ]
        }
    peak_profile = EXTRACT_PEAK_PROFILE.out.peak_profile.map { meta, profile, _locations -> [meta, profile] }
    peak_locations = EXTRACT_PEAK_PROFILE.out.peak_profile.map { meta, _profile, locations -> [meta, locations] }
    // PoSTcode: reformat profile + codebook, train the model, then assign spots
    POSTCODE_PREPROCESS(peak_profile.join(codebook).join(n_cycle))
    POSTCODE_DECODE(POSTCODE_PREPROCESS.out.for_decoding.join(peak_locations))
    POSTCODE_POSTPROCESS(POSTCODE_DECODE.out.model_params_and_losses.join(peak_locations))
    // Contrsuct the spatial data object
    TO_SPATIALDATA(
        POSTCODE_POSTPROCESS.out.decoded_profile.combine(TILED_SEGMENTATION.out.geojson, by: 0).combine(image_stack, by: 0)
    )
    SPATIALDATA_EXPORTOMEROTABLE(TO_SPATIALDATA.out.spatialdata)
    if (params.importsegmentation) {
        def importsegCellsInput = SPATIALDATA_EXPORTOMEROTABLE.out.cells_csv
            .combine(channel.from(params.importsegmentation), by: 0)
            .filter { _meta, _csv, image_id, host, table_name, roi_name, out_dir ->
                [image_id, host, table_name, roi_name, out_dir].every { it -> it != null && it.toString().trim() }
            }
            .map { meta, csv, image_id, host, table_name, roi_name, out_dir ->
                [meta, csv, image_id, host, table_name + "_" + segmentation_method, roi_name + "_" + segmentation_method, out_dir]
            }
        def importsegTranscriptsInput = SPATIALDATA_EXPORTOMEROTABLE.out.transcripts_csv
            .combine(channel.from(params.importsegmentation), by: 0)
            .filter { _meta, _csv, image_id, host, table_name, roi_name, out_dir ->
                [image_id, host, table_name, roi_name, out_dir].every { it -> it != null && it.toString().trim() }
            }
            .map { meta, csv, image_id, host, table_name, roi_name, out_dir ->
                [meta, csv, image_id, host, table_name + "_transcripts", roi_name + "_transcripts", out_dir]
            }
        OMERO_IMPORTSEGMENTATION(importsegCellsInput.mix(importsegTranscriptsInput))
    }
    SPATIAL_GENERATEVITESSCECONFIG(
        TO_SPATIALDATA.out.spatialdata.map { meta, sdata ->
            def raw_name = "raw_image"
            def label_name = "cell_labels"
            def table_name = "table"
            def base_url = (params.http_base_url ?: "http://webatlas.cog.sanger.ac.uk/s3").toString().replaceAll('/+$', '')
            def http_base_url = "${base_url}/${sdata.name}"
            return [meta, sdata, raw_name, label_name, table_name, http_base_url]
        }
    )

    emit:
    spatialdata     = TO_SPATIALDATA.out.spatialdata // channel: [ val(meta), [ spatialdata ] ]
    vitessce_config = SPATIAL_GENERATEVITESSCECONFIG.out.vitessce_config // channel: [ val(meta), path(vitessce_config) ]
}
