# Atlantic salmon B-cell receptor repertoire analysis following SAV3 infection

## Overview

This repository contains the R analysis scripts associated with the study of early B-cell receptor repertoire responses to salmonid alphavirus subtype 3 (SAV3) infection in Atlantic salmon (Salmo salar).

Expressed immunoglobulin heavy-chain (IGH) repertoires were reconstructed using MiXCR from bulk RNA sequencing of FACS-sorted IgM⁺IgD⁺ B cells collected from the head kidney (HK) and spleen at 3 weeks post-infection (3 wpi).

The dataset comprises 12 biological samples distributed across four experimental groups (n = 3 per group):

- HKC: Head kidney, control
- HKI: Head kidney, infected
- SpC: Spleen, control
- SpI: Spleen, infected

## Analysis workflow

The analysis includes:

- Clonotype abundance, richness, and diversity
- Clonotype abundance distributions and inequality
- CDR3 amino-acid length and motif composition
- Public clonotype identification and sharing
- IGHV- and IGHJ-family usage and pairing
- V-J-CDR3 length classes
- CDR3 sequence similarity-based networks and lineages
- V-region somatic hypermutation
- Nucleotide-substitution spectra
- Regional replacement-to-silent mutation patterns
- Statistical analyses and figure generation

MiXCR counts are interpreted as transcript-based abundance measures rather than direct estimates of B-cell numbers. Similarity-based lineages describe sequence relationships and do not establish common clonal ancestry.

## Data availability

Raw RNA-sequencing data are publicly available from the NCBI Sequence Read Archive under BioProject PRJNA1058957:

https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1058957

IGH repertoires were reconstructed using MiXCR (v4.7.0) with a custom Atlantic salmon germline reference compiled from IMGT-annotated immunoglobulin sequences from both IGH loci.

The curated Atlantic salmon MiXCR reference library is available from the corresponding author upon reasonable request.

## Software and R packages

- R version 4.6.1
- MiXCR version 4.7.0
- immunarch
- dplyr
- tidyr
- vegan
- ggplot2
- pheatmap
- stringdist
- igraph

Additional R packages required for specific analyses are listed in the analysis script.

## Running the analysis

The repository contains two R analysis scripts:

- `BCR_repertoire_analysis.R`: Clonotype abundance, richness, diversity, CDR3 length and motif composition, public clonotypes, germline-family usage and pairing, and CDR3 similarity-based networks and lineages.
- `BCR_mutation_analysis.R`: V-region mutation burden and frequency, nucleotide-substitution spectra, replacement-to-silent mutation patterns, and associated statistical analyses.

To run the analyses:

1. Download or clone this repository.
2. Install the required R packages.
3. Prepare the required MiXCR-exported clonotype and mutation tables.
4. Open the relevant analysis script in R or RStudio.
5. Modify the input and output file paths to match your local computing environment.
6. Run the relevant sections of each script in order.

The main analysis script is `BCR_repertoire_analysis.R`.

1. Download or clone this repository.
2. Install the required R packages.
3. Prepare the MiXCR-exported clonotype and mutation tables required by the analysis.
4. Open the analysis script in R or RStudio.
5. Modify the input and output file paths to match your local computing environment.
6. Run the relevant sections of the script in order.

## Citation

If you use the scripts provided in this repository, please cite the associated manuscript and the corresponding version-specific Zenodo archive.

## Contact

For questions regarding the analysis scripts, data, or custom germline reference, please contact the corresponding author of the associated manuscript.
