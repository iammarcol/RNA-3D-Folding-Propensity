# RNA 3D Model Explorer

Official repository for the project **RNA Model Explorer: A Family-Centric Atlas of Predicted RNA Tertiary Structures**.

**Website:** [https://rfam.bioinfo.se/](https://rfam.bioinfo.se/)

## Overview

RNA Model Explorer is an interactive database designed to facilitate the exploration of RNA structural space across more than 4,000 Rfam families.

The database provides predicted RNA tertiary structures generated using multiple structure prediction methods, enabling comparative analysis of individual RNA representatives and structural conservation within RNA families.

## Structure Prediction Methods

The database integrates predictions from five RNA structure prediction methods:

- AlphaFold 3 (AF3)
- Nucleo
- Mol1
- Boltz2
- OpenDDE v2

## Features

- Search and browse RNA structures by Rfam family accession.
- Visualize individual RNA structures and multiple family representatives.
- Compare structures predicted by different methods.
- Perform interactive structural superposition.
- Explore prediction confidence and structural similarity metrics.
- Download individual predicted structures or complete family-level structure collections.
- Access corresponding Rfam family annotations.

## Structural Metadata

Available metadata include:

- RNA sequence identifiers and sequence lengths.
- Prediction confidence scores (pTM).
- Mean predicted local distance difference test scores (pLDDT), where available.
- Within-family structural similarity (TM-score).
- Structural agreement between prediction methods.

Additional structural comparisons and experimental structure benchmarks will be incorporated as they become available.

## Repository Structure

| Directory | Description |
|-----------|-------------|
| `content/models/` | Rfam family pages and metadata |
| `layouts/` | Hugo website templates |
| `assets/` | Website stylesheets |
| `static/js/` | Interactive visualization and search functionality |
| `static/data/` | Database indices and prediction metadata |
| `static/metadata/` | RNA- and family-level structural metadata |
| `static/pdb/` | AlphaFold 3 predictions |
| `static/pdb_nucleo/` | Nucleo predictions |
| `static/pdb_mol1/` | Mol1 predictions |
| `static/pdb_boltz2/` | Boltz2 predictions |
| `static/pdb_opendde_v2/` | OpenDDE v2 predictions |

## Implementation

RNA Model Explorer is built using [Hugo](https://gohugo.io/) and
[3Dmol.js](https://3dmol.org/) for interactive molecular visualization.

Predicted structures are distributed as compressed PDB files, allowing
efficient storage and on-demand loading of structural representatives.

## Running Locally

Clone the repository and launch the Hugo development server:

    git clone https://github.com/iammarcol/rna-3d-folding-propensity.git
    cd rna-3d-folding-propensity
    hugo server --watch=false

The website will be available at `http://localhost:1313/`.

## Citation

If you use RNA Model Explorer in your research, please cite:

**RNA Model Explorer: A Family-Centric Atlas of Predicted RNA Tertiary Structures.**

Full publication details will be added when available.

## Acknowledgements

RNA Model Explorer builds upon the Rfam database and recent advances in
RNA tertiary structure prediction.

## Contact

For questions, suggestions or technical issues, please open an issue
in this repository.
