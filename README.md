# PaSTa

PaSTa (Pan-spatial transcriptomics analysis) is a Nextflow pipeline for
image-based spatial transcriptomics. It takes microscopy images through to
decoded transcripts, cell segmentation and a SpatialData dataset, with optional
Vitessce and OMERO export.

PaSTa was previously called **Image-ST**. The repository is now
<https://github.com/cellgeni/PaSTa>.

The pipeline supports:

- in situ sequencing-like encoding
- MERFISH-like encoding
- RNAScope-like labelling (peak counting without decoding)

The main steps are:

1. image registration with MicroAligner or VALIS
2. tiled cell segmentation with Cellpose, StarDist, InstanSeg or DeepCell (Mesmer)
3. spot (peak) calling with Spotiflow
4. peak profile extraction and transcript decoding with PoSTcode
5. conversion to SpatialData
6. optional export of cell and transcript tables to OMERO, and Vitessce
   configuration

## Requirements

- Nextflow 26.10 or later, which the `nf-prov` 1.8.0 plugin needs. The
  version is enforced in `nextflow.config`.
- Docker or Singularity/Apptainer
- Access to the input images and codebook files named in the params file
- Internet access when the pipeline starts, because it loads the
  [nf-core institutional configs](https://github.com/nf-core/configs)

Installation guides:

- Nextflow: <https://www.nextflow.io/docs/latest/install.html>
- Docker: <https://docs.docker.com/get-docker/>
- Singularity/Apptainer: <https://apptainer.org/docs/>

## Quick Start

Clone the repository:

```bash
git clone https://github.com/cellgeni/PaSTa.git
cd PaSTa
```

Copy one of the parameter templates and edit it for your data:

```bash
cp params_templates/image_series_template.yaml params.yaml
```

Run the pipeline:

```bash
nextflow run . \
  -profile local,docker \
  --workflow decoding_image_series \
  -params-file params.yaml \
  -resume
```

On the Sanger farm, use the LSF and Singularity profiles:

```bash
nextflow run . \
  -profile lsf,singularity \
  --workflow decoding_image_stack \
  -params-file params.yaml \
  -c run.config \
  -resume
```

## Workflows

Select the workflow with `--workflow`.

| Workflow | Input parameter | What it runs |
| --- | --- | --- |
| `decoding_image_series` | `images` | Registers separate per-cycle images (MicroAligner or VALIS), then segments, calls peaks, decodes with PoSTcode and writes SpatialData, OMERO tables and a Vitessce config |
| `decoding_image_stack` | `image_stack` | Same as above, but starts from one multi-cycle stack per sample, so no registration is run |
| `peak_counting_image_series` | `images` | Registers samples that have more than one image with MicroAligner, then segments, calls peaks and writes SpatialData. A sample with a single image (for example RNAScope-like data) is used as it is. There is no decoding |
| `peak_counting_image_stack` | `image_stack` | Segments, calls peaks and writes SpatialData from one stack per sample. There is no registration or decoding |

## Parameter Files

Use the templates in `params_templates/` as starting points:

- `image_series_template.yaml`: separate per-cycle image files
- `image_stack_template.yaml`: stacked multi-cycle image files, with optional
  OMERO import
- `template_RNAscope.yaml`: RNAScope-like peak counting

For RNAScope-like data with many images, `bin/generate_RNAScope_params_yaml.py`
writes an `images` entry for every file that matches a glob, with each file
name as its sample ID:

```bash
python bin/generate_RNAScope_params_yaml.py "/path/to/images/*.ome.tif" --out_name params.yaml
```

### Parameters

| Parameter | Used by | Purpose | Default / example |
| --- | --- | --- | --- |
| `workflow` | all runs | Selects the workflow (see above) | required |
| `images` | `*_image_series` | Sample IDs and per-cycle image paths | `[[{ id: sample_1 }, ["cycle1.ome.tif", "cycle2.ome.tif"]]]` |
| `image_stack` | `*_image_stack` | Sample IDs and stacked multi-cycle image paths | `[[{ id: sample_1 }, "multi_cycle_stack.ome.tif"]]` |
| `codebook` | decoding | Codebook and readout files per sample. Use a placeholder such as `./dummy.txt` for the readout file if the data is not MERFISH-like | `[[{ id: sample_1 }, "codebook.xlsx", "./dummy.txt"]]` |
| `n_cycle_int` | `decoding_image_stack` | Number of imaging cycles in each stack. For image series this is taken from the number of images | `[[{ id: sample_1 }, 7]]` |
| `registration_method` | `decoding_image_series` | `microaligner` or `valis` | `"microaligner"` |
| `reference_cycle` | MicroAligner | Cycle that the others are registered to (1-based) | `1` |
| `reference_channel` | MicroAligner | Name of the channel used for registration | `"DAPI"` |
| `ch_channel_names_json` | VALIS | Optional channel names for the merged image, as a JSON file per sample mapping each slide to its channel names. Samples without one keep VALIS's default channel names | `[[{ id: sample_1 }, "channel_names.json"]]` |
| `segmentation_method` | all | `CELLPOSE`, `STARDIST`, `INSTANSEG` or `DEEPCELL` | `"CELLPOSE"` |
| `cell_diameters` | Cellpose | Expected cell diameters in pixels | `[30]` |
| `chs_to_call_peaks` | all | Channel indexes used for peak calling | `[1, 2]` |
| `http_base_url` | Vitessce config | Base URL the SpatialData output will be served from | `"http://webatlas.cog.sanger.ac.uk/s3/"` |
| `importsegmentation` | optional OMERO import | OMERO target per sample (see [OMERO import](#omero-import)) | `null` |
| `out_dir` | all | Output directory | `"./output"` |

The `id` in the metadata must match across all the inputs for one sample, such
as `images` or `image_stack`, `codebook`, `n_cycle_int`,
`ch_channel_names_json` and `importsegmentation`.

Example image-series params:

```yaml
chs_to_call_peaks: [1]
registration_method: microaligner
reference_channel: DAPI
segmentation_method: CELLPOSE
cell_diameters: [30]

codebook:
  - [
      { id: sample_1 },
      "codebook.xlsx",
      "./dummy.txt",
    ]

images:
  - [
      { id: sample_1 },
      [
        "cycle1.ome.tif",
        "cycle2.ome.tif",
        "cycle3.ome.tif",
      ],
    ]
```

Example image-stack params:

```yaml
chs_to_call_peaks: [1]
segmentation_method: CELLPOSE
cell_diameters: [30]

n_cycle_int:
  - [{ id: sample_1 }, 7]

codebook:
  - [
      { id: sample_1 },
      "codebook.xlsx",
      "./dummy.txt",
    ]

image_stack:
  - [
      { id: sample_1 },
      "multi_cycle_multi_channel.ome.tif",
    ]
```

### OMERO import

The decoding workflows can import the cell and transcript tables into OMERO.
Each `importsegmentation` entry is:

```yaml
importsegmentation:
  - [
      { id: sample_1 },
      12345,                 # OMERO image ID
      "omero.example.org",   # OMERO host
      "spots",               # table name prefix
      "cells",               # ROI name prefix
      "./omero_zarr",        # folder for the intermediate zarr
    ]
```

The pipeline imports two tables per sample. The cell table gets the
segmentation method appended to both prefixes, for example `spots_CELLPOSE`.
The transcript table gets `_transcripts` appended. Entries with an empty field
are skipped.

The OMERO login is read from Nextflow secrets:

```bash
nextflow secrets set OMERO_USER <username>
nextflow secrets set OMERO_PASSWORD <password>
```

## Runtime Configuration

Use a Nextflow config file such as `run.config` to override resources, process
arguments, queues or output locations without editing the pipeline. Defaults
are in `conf/module.config`.

Example:

```groovy
process {
  withName: POSTCODE_PREPROCESS {
    // Peak profiles are split per cycle with --channel_orders
    // (default [0,1,2,3,4]: 5 channels per cycle, channel 0 = DAPI dropped).
    ext.args = "--codebook_targer_col Gene --codebook_code_col Code --coding_col_prefix 'Readout_*'"
  }

  withName: POSTCODE_DECODE {
    memory = { 20.GB * task.attempt }
  }

  withName: TO_SPATIALDATA {
    memory = { 20.GB * task.attempt }
    ext.args = "--feature_col 'Name' --expansion_in_pixels 30 --save_label_img False --min_prob 0.95"
  }
}
```

Then pass the config with `-c run.config`.

The spot probability cut-off for decoded transcripts (`--min_prob`) is applied
in `TO_SPATIALDATA`.

Profiles defined in `nextflow.config`:

- `local`: local executor
- `lsf`: Sanger LSF, using the nf-core `sanger` institutional config and the
  `imaging` queue
- `docker`: run in Docker containers
- `singularity`: run in Singularity containers

Profiles can be combined, for example `-profile lsf,singularity`.

The Spotiflow and Cellpose steps request a GPU through LSF `clusterOptions` in
`conf/module.config`. Change these for other schedulers.

## Outputs

The pipeline publishes its results with Nextflow workflow outputs: the
`publish:` section and the `output {}` block in `main.nf`. Files are copied
under `params.out_dir`, which defaults to `./output`:

| Path | Contents | Workflows |
| --- | --- | --- |
| `spatialdata/<id>.sdata` | SpatialData dataset: raw image, cell shapes, transcripts or peaks, a cell-by-gene table, and cell labels when `--save_label_img True` is set (it is in `conf/module.config`) | all |
| `spatialdata/<id>_count_matrix.csv`, `spatialdata/<id>_cell_props.csv` | Cell-by-gene counts and cell properties, when produced | all |
| `segmentation/` | Merged cell segmentation (GeoJSON) | all |
| `peaks/` | Spotiflow peak calls (CSV) | all |
| `peak_profiles/` | Peak intensity profiles and locations used for decoding | decoding |
| `decoded/` | PoSTcode decoded transcripts (CSV) | decoding |
| `omero_tables/` | Cell and transcript tables in OMERO format | decoding |
| `vitessce/` | Vitessce configuration | decoding |
| `registration_configs/` | MicroAligner registration configs | runs that use MicroAligner |

Intermediate files stay in the Nextflow `work/` directory. `nextflow.config`
sets `cleanup = true`, so `work/` is deleted after a successful run, which
means `-resume` only helps after a failed run.

Provenance reports from the `nf-prov` plugin (1.8.0) are off by default. To
turn them on, add this to your run config and pass it with `-c`:

```groovy
prov.enabled = true
```

The reports, a BioCompute Object (`bco.json`) and a Workflow Run RO-Crate
(`ro-crate-metadata.json`), are written to `provenance/` under
`params.out_dir`.

To view a SpatialData output in napari, install `napari-spatialdata` and run:

```bash
python -m napari_spatialdata view <path_to_spatialdata_dataset>
```

## Development And Testing

The pipeline is structured as a workflow of workflows:

- `main.nf` holds the unnamed entry workflow. It picks a named workflow from
  `params.workflow`, then publishes its outputs through the `publish:` section
  and the `output {}` block.
- `workflows/main.nf` holds the named workflows
  (`DECODE_PEAKS_FROM_IMAGE_SERIES`, `EXTRACT_AND_DECODE`,
  `REGISTER_AND_PEAK_COUNTING`, `SIMPLE_PEAK_COUNTING`). Each one takes its
  inputs through `take:` and returns its results through `emit:`.

Modules and subworkflows are organised under:

- `modules/local/`: pipeline-specific modules
- `modules/sanger-cellgeni/` and `subworkflows/sanger-cellgeni/`: shared
  modules installed from [cellgeni/nf-modules](https://github.com/cellgeni/nf-modules)
  and tracked in `modules.json`

Many of the shared modules have nf-test tests in their `tests/` directories.
Run one with:

```bash
nf-test test <path/to/main.nf.test>
```

## Troubleshooting

### Singularity cache fills `$HOME`

Set a project-local cache directory before running:

```bash
singularity cache clean
export SINGULARITY_CACHEDIR=./singularity_image_dir
export NXF_SINGULARITY_CACHEDIR=./singularity_image_dir
```

### Process-specific parameters need changing

Override module arguments in a Nextflow config file with `ext.args`:

```groovy
process {
  withName: POSTCODE_PREPROCESS {
    ext.args = "--codebook_targer_col Gene --codebook_code_col Code"
  }
}
```

The PoSTcode option really is spelled `--codebook_targer_col`.

### Pretrained model download fails

The pretrained models for deep-learning tools such as Spotiflow and Cellpose
should already be included in the pipeline containers. If a process tries to
download a model at runtime, or fails because a model is missing, please report
it as a container or pipeline issue.

## Citation

If you use PaSTa, please cite it and the tools it builds on. The metadata for
both is in `CITATION.cff`.

## License

This project is distributed under the MIT license. See `LICENSE`.
