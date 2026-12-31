# Screening open records for second uses of medicines

Tables and programs behind the paper of the same name. Every table is an aggregate of public files; no record of a person is included, and no medicine is tested against an outcome.

- `screen_design/`: the simulation of a screen of candidate medicine and outcome pairs (`simcore.py`, `run_grid.py`) and its result tables, with the checks (`checks_fdr.py`, `checks_independent.py`, `tail_check.py`). `central.csv` holds the central case for every design, including `d_bulk` (spread fitted to the bulk of the candidates, no controls) and `fcal_fresh` (30 controls per source, repeated in a fresh source); `sensitivity.csv` holds the variants, including bias with heavy tails (`heavy_tail_t3`).
- `known_nulls/`: the 297 known-null pairs (`pairs.tsv`), the 132 rejected pairs with the reason for each (`rejected.tsv`) and the script that built them from the source lists.
- `survey_power/`: expected deaths, linkage counts, life-table comparison and the smallest detectable hazard ratio for the National Health Interview Survey linked to death records, and the medicine-class power table for the National Health and Nutrition Examination Survey.
- `genetic/`: the GWAS Catalog replication counts (`gwas_*.csv`, `loci.py`) and the cholesterol and coronary disease check at four drug-target genes (`s1_extract.py`, `s2_analysis.py`, `top5_variants.tsv`).

The programs read the public source files named in the paper (NCHS linked mortality files, NHANES files, the GWAS Catalog tables, the lipid and coronary disease summary tables). They need Python 3 with numpy, pandas and scipy. Paths at the top of each script point to the folder where the source files were kept and must be changed.
