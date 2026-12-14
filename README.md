# Multisystem genetic sharing reveals physical, cognitive and metabolic profiles of brain disorders

This repository contains analysis and figure code for a study of genetic sharing across 17 brain disorders and 78 screening phenotypes. The release uses clinically diagnosed anorexia nervosa from PGC ED3 file 65311251. The figure code corresponds to six main figures and five supplementary figures, including the alternative study design illustration.

## Data and software

The [GWAS inventory](data/gwas_resources.tsv) lists release identifiers, source publications, and provider links. The [reference inventory](data/reference_resources.tsv) lists LD, molecular and cellular resources. Obtain third-party data from the providers and follow their terms. The [environment](environment/versions.tsv) records actual software versions, the pleioh2g commit, and simulation seeds.

## Reproduce the figures and export the tables

Install the Python packages in environment/requirements.txt and use a system with Arial available. The input directory requires the full 3,978-row Supplementary_Tables.xlsx and the matching Source_Data.xlsx with variant tracks. Availability of the workbooks is subject to their component data rights.

    python rebuild.py /path/to/workbooks /path/to/statistical/python

The command exports the 13 frozen tables as TSV and generates PDF, SVG, TIFF and PNG. All 11 PNGs were reproduced pixel for pixel in an isolated working directory using the original study workbooks. The script exports reported estimates from the workbooks.

## Upstream analysis

The [workflow notes](analysis/README.md) describe input contracts, execution order, and the verified scope. Raw-GWAS-to-results reproduction has not been fully verified. The original GWAS, reference genotypes, and upstream software packages are external dependencies.

## Citation and license

Cite the release using CITATION.cff. Original code is released under MIT. Third-party resources retain their original terms. The deposit README identifies the license for the released derived data.
