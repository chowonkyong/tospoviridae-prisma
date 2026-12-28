# tospoviridae-prisma

PRISMA-guided cleaning and metadata check of 9,630 included Tospoviridae sequence records from NCBI Nucleotide, retrieved 25 December 2026.

Authors: Hoseong Choi, Bong Choon Lee and Won Kyong Cho (corresponding).

Funding: Korea Basic Science Institute (National Research Facilities and Equipment Center) grant funded by Ministry of Education (Grant No. 2022R1A6C101B724).

## Contents

- `data/`: record-level and summary data
- `scripts/`: retrieval, analysis, figure and table scripts
- `tables/`: main and supplementary tables

Record counts are not field prevalence. Segment counts are reported separately and are never summed into genome counts.

Figure PNG/PDF and Excel originals are in the Zenodo archive package; figures can be regenerated with the scripts in `scripts/`. Supplementary tables are provided here as CSV files converted sheet by sheet from the Excel workbook.

Large CSV files are split into `.partNN.csv` files, each with the header row, for GitHub upload limits. Restore by keeping the header from part01 and appending rows from later parts without their headers.
