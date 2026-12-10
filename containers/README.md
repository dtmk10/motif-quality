# Reproducible containers

This directory contains Docker recipes for the containers used by the
`matrix-quality` pipeline. The recipes for the custom CBGR images are adapted
from the reference project in
`data/CBGR-jaspar_curation_pipeline-75e5c33b8102/containers/` and from the
upstream `matrix-clustering_stand-alone` repository.

The remaining tools are pulled directly from public registries and need no
recipe here.

## Container map

| Process(es) | Image referenced in `conf/modules.config` | Recipe |
| --- | --- | --- |
| `SPLIT_MOTIFS`, `COMBINE_BACKGROUND` | `docker://cbgr/jaspar_curation_base:0.9.1` | `base_container/` |
| `MOTIF_TRIMMING` | `docker://cbgr/matrix_clustering:1.1.5` | `matrix_clustering/` |
| `BACKGROUND_MODEL`, `MATRIX_QUALITY` | `docker://biocontainers/rsat:20240507_cv1` | pulled (Biocontainers) |
| `BEDTOOLS_GETFASTA` | `quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0` | pulled (Biocontainers) |
| `BIASAWAY` | `quay.io/biocontainers/biasaway:3.3.0--py_0` | pulled (Biocontainers) |

## Build the custom images

```bash
docker build -t cbgr/jaspar_curation_base:0.9.1 containers/base_container
docker build -t cbgr/matrix_clustering:1.1.5 containers/matrix_clustering
```

The `matrix_clustering` recipe clones
`https://github.com/jaimicore/matrix-clustering_stand-alone`. Pin it to the
revision the image should match with:

```bash
docker build \
    --build-arg MATRIX_CLUSTERING_REF=<branch|tag|commit> \
    -t cbgr/matrix_clustering:1.1.5 \
    containers/matrix_clustering
```

## Pull the public images

```bash
apptainer pull container_cache/biocontainers-rsat-20240507_cv1.img \
    docker://biocontainers/rsat:20240507_cv1

apptainer pull container_cache/quay.io-biocontainers-bedtools-2.31.1--hf5e1c6e_0.img \
    docker://quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0

apptainer pull container_cache/quay.io-biocontainers-biasaway-3.3.0--py_0.img \
    docker://quay.io/biocontainers/biasaway:3.3.0--py_0
```

## BiasAway

The `BIASAWAY` process uses the dedicated Bioconda BiasAway image
(`quay.io/biocontainers/biasaway:3.3.0--py_0`), which ships the `biasaway`
command and its `ushuffle` extension. The base container also contains a
BiasAway install for legacy builds, but the pipeline itself uses the dedicated
image.
