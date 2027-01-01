# Mapping Research Trends in Machine Learning and Deep Learning for Diabetic Foot Ulcer Image Segmentation

## Project overview

This repository contains the R script, bibliometric analysis outputs, CSV files, and figures for a study examining research trends in machine learning (ML) and deep learning (DL) for diabetic foot ulcer (DFU) image segmentation.

The study focuses on publication patterns, collaboration, keyword relationships, thematic development, and research gaps, with particular attention to cross-dataset generalisability, explainability, and reproducibility.

## Research objectives

- Map the development of research on ML and DL for DFU image segmentation.
- Describe annual scientific production and publication trends.
- Examine productive authors, institutions, and countries.
- Explore author, institutional, and international collaboration.
- Analyse author-keyword frequency and keyword co-occurrence.
- Examine thematic evolution and identify research gaps relevant to generalisability, explainability, and reproducibility.

## Data sources

The bibliographic records for this project were collected from:

- OpenAlex
- PubMed
- Europe PMC

The analysis uses exported bibliographic records that were merged and processed in R. Refer to the R script for the implemented workflow and processing details.

## Repository structure

```text
dfu-image-segmentation-bibliometric-analysis/
├── README.md
├── Full Bibliometric Analysis.R
├── Figures/
│   ├── Annual Evolution of the 10 Most Frequent Research Keywords.png
│   ├── Annual Scientific Production.png
│   ├── author collaboration network.png
│   ├── Country_Collaboration_Network.png
│   ├── Country_Collaboration_Network_Final.png
│   ├── Institutional_Collaboration_Network.png
│   ├── international country collaboration network.png
│   ├── keyword Co-occurrence network.png
│   ├── Research gap assessment.png
│   ├── thematic Evolution of DFU Image Segmentation.png
│   ├── top 10 countries by publication output.png
│   ├── top 10 institutions by publication.png
│   ├── top 10 most productive.png
│   └── top 20 most frequent author keywords.png
├── CSV/
│   ├── 54_records_missing_abstracts.csv
│   ├── DFU_Bibliometric_Analysis_67_Records.csv
│   ├── DFU_Research_Gap_Summary.csv
│   ├── Fulltext_Screening_Results.csv
│   ├── Metadata_Verification_67_Studies.csv
│   ├── NA_records_for_screening.csv
│   ├── OSF_pending_verification.csv
│   ├── other_type_records_review.csv
│   ├── pending_records_19.csv
│   ├── Provisional_Included_Studies.csv
│   ├── Verified_Metadata_67_Studies.csv
│   └── Verified_Metadata_67_Studies_Clean.csv
└── .gitignore
```

**Note:** The folder screenshots also show additional CSV files whose full filenames are truncated. Add their exact filenames to this tree after checking them in File Explorer. The tree above is a guide and should be kept in sync with the files actually committed to the repository.

## Analysis workflow

The R script (`Full Bibliometric Analysis.R`) documents the analysis workflow. The project outputs shown in the repository include:

1. Bibliographic record preparation and merging.
2. Metadata verification and cleaning.
3. Record screening and review of records requiring further verification.
4. Descriptive bibliometric analysis.
5. Annual scientific production and keyword trends.
6. Author, institutional, country, and international collaboration analysis.
7. Keyword co-occurrence analysis.
8. Thematic evolution and research-gap assessment.

Run the script in the order provided in the file. Review and update local file paths before running it on another computer.

## Main output categories

### Figures

The `Figures/` folder contains visual outputs, including:

- Annual scientific production and keyword evolution.
- Author collaboration networks.
- Country and institutional collaboration networks.
- International country collaboration.
- Keyword co-occurrence.
- Thematic evolution.
- Publication output by country and institution.
- Research-gap assessment.

### CSV files

The `CSV/` folder contains data and intermediate/final tables related to:

- Bibliometric records.
- Verified and cleaned metadata.
- Full-text screening.
- Records missing abstracts or requiring screening.
- Provisional inclusion and pending verification.
- Research-gap analysis.

Check each CSV's status before treating it as a final analytical dataset. Files labelled as pending, provisional, missing, or for review represent work requiring verification and should not automatically be interpreted as final included-study data.

## Reproducibility

To reproduce the analysis:

1. Clone or download this repository.
2. Open `Full Bibliometric Analysis.R` in RStudio.
3. Install the R packages required by the script.
4. Update input and output paths to match your local folder structure.
5. Place the required source bibliographic exports in the locations expected by the script.
6. Run the script and compare the generated outputs with the committed CSV files and figures.

The exact package requirements and file paths should be taken from the R script. Local paths used on the original computer may need to be changed before execution.

## Important notes

- Screening and metadata-verification decisions should be checked against the underlying records and, where applicable, full-text articles.
- A bibliometric map or network visualisation describes patterns in the available bibliographic data; it does not by itself establish clinical effectiveness or model performance.
- Do not interpret provisional or pending records as confirmed inclusions.
- Before making the repository public, check that all uploaded files can legally and ethically be shared. Do not upload copyrighted full-text articles or confidential material.

## Citation and reuse

If you use this repository, please cite the associated research manuscript once it is publicly available. Until then, cite the repository URL and record the access date, where appropriate.

## Project status

This repository is intended to document the bibliometric analysis workflow and its outputs. Update this README when the analysis, screening decisions, figures, or manuscript status changes.
