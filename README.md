# Atlantic salmon B-cell receptor repertoire analysis following SAV3 infection

## Overview

This repository contains the R analysis scripts associated with the study of early B-cell receptor (BCR) repertoire responses to salmonid alphavirus subtype 3 (SAV3) infection in Atlantic salmon (*Salmo salar*).

Expressed immunoglobulin heavy-chain (IGH) repertoires were reconstructed using MiXCR from bulk RNA sequencing of FACS-sorted IgM⁺IgD⁺ B cells collected from the head kidney (HK) and spleen at 3 weeks post-infection (3 wpi).

The dataset comprises 12 independent biological samples distributed across four experimental groups (n = 3 per group):

- HKC: Head kidney, control
- HKI: Head kidney, infected
- SpC: Spleen, control
- SpI: Spleen, infected

Head kidney and spleen samples were obtained from different fish and were therefore treated as independent, unpaired biological replicates.

## Analysis workflow

### BCR repertoire characterization

- Clonotype abundance, richness, and diversity
- Clonotype abundance distributions and inequality
- CDR3 amino-acid length and motif composition
- Public clonotype identification and sharing
- IGHV- and IGHJ-family usage and pairing
- V-J-CDR3 length classes
- CDR3 sequence similarity-based networks and lineages
- Statistical analyses and figure generation

### Somatic hypermutation analysis

- V-region substitution burden and frequency
- Quality control of V-region germline assignments
- Identification of recurrent nucleotide mismatches potentially associated with unrepresented germline genes or alleles
- Filtering based on V-region identity to the assigned germline reference
- Recurrent-substitution filtering
- Nucleotide-substitution spectra
- Transition and transversion frequencies
- CDR1–CDR2 mutation burden and replacement-to-silent ratios
- Relationships between clonotype transcript abundance and mutation burden
- Comparisons across clonotype categories and abundance classes
- Sensitivity analyses
- Statistical analyses and figure generation

The primary mutation analysis combines a ≥95% V-region identity threshold with recurrent-substitution filtering to reduce the potential contribution of germline-associated mismatches to somatic hypermutation (SHM) estimates.

Sensitivity analyses evaluate the influence of alternative V-region identity thresholds, exclusion of potentially problematic IGHV assignments, minimum read-support criteria, and recurrence-filtering strategies on substitution frequency estimates and their statistical interpretation.

## Analytical considerations

MiXCR counts are interpreted as transcript-based abundance measures rather than direct estimates of B-cell numbers.

Similarity-based lineages describe sequence relationships among clonotypes and do not establish common clonal ancestry.

Recurrent nucleotide mismatches may reflect incomplete germline reference representation, genuine somatic mutations, or technical errors. The mutation-filtering strategy is therefore intended to provide conservative estimates of SHM, while recognizing that genuinely highly mutated clonotypes may also be excluded.

Statistical analyses treat individual fish as independent biological replicates.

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

Additional R packages required for specific analyses are specified in the respective analysis scripts.

## Running the analysis

The repository contains two R analysis scripts:

**`BCR_repertoire_analysis.R`**

Contains the analyses of clonotype abundance, richness, diversity, CDR3 length and motif composition, public clonotypes, germline-family usage and pairing, CDR3 similarity-based networks and lineages, and associated statistical analyses and figure generation.

**`BCR_mutation_analysis.R`**

Contains the V-region mutation analyses, germline-associated mismatch quality control, V-region identity and recurrent-substitution filtering, nucleotide-substitution spectra, CDR1–CDR2 mutation burden and replacement-to-silent ratios, sensitivity analyses, and associated statistical analyses and figure generation.

To run the analyses:

1. Download or clone this repository.
2. Install the required R packages.
3. Prepare the required MiXCR-exported clonotype and mutation tables.
4. Open the relevant analysis script in R or RStudio.
5. Modify the input and output file paths to match your local computing environment.
6. Review the analysis parameters and run the relevant sections of each script in order.

## Citation

If you use the scripts provided in this repository, please cite the associated manuscript and the corresponding version-specific Zenodo archive.

## Contact

For questions regarding the analysis scripts, data, or custom germline reference, please contact the corresponding author of the associated manuscript.
