# UCI Heart Disease data (not included)

The heart-disease example (Supplementary Section S11) and the plasmode cells of the single-site and family-wise simulation studies use the processed files of the four centres of the UCI Heart Disease database (Cleveland, Hungary, Switzerland, Long Beach VA). The files are not redistributed with this code. To run these steps:

1. Download the Heart Disease dataset from the UCI Machine Learning Repository: A. Janosi, W. Steinbrunn, M. Pfisterer, R. Detrano, *Heart Disease*, UCI Machine Learning Repository (1989), https://doi.org/10.24432/C52P4X (licence: CC BY 4.0).
2. Put the four files `processed.cleveland.data`, `processed.hungarian.data`, `processed.switzerland.data` and `processed.va.data` in `data/heart_disease/raw_uci/` (or in `<DATA>/heart_disease/raw_uci/` if you set `DATA=...` for `make`, or `SITECAL_DATA` for single scripts).
3. Run `make check-inputs`. It compares the files with `SHA256SUMS.txt`, the checksums of the files used for the article. A different checksum is reported, not refused; the results may then differ from the article's.

Steps that need the files: `make protocol1` (the plasmode population, the main heart-disease analysis and its resplits, and the plasmode cells of the single-site and family-wise studies) and `make protocol2` (the cholesterol sensitivity analysis and the heart-disease federation of the margin study). Each of these steps stops with a message naming the missing files.

The example uses the federated split of FLamby's Fed-Heart-Disease benchmark (Ogier du Terrail et al., NeurIPS 2022 Datasets and Benchmarks Track), re-implemented in `experiments/heart_disease/flamby_split.py` (MIT notice in `experiments/heart_disease/FLAMBY_LICENSE.txt`).
