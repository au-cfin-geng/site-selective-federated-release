# PI-CAI scripts on synthetic inputs

`run_synthetic_example.py` shows how the scripts in `experiments/picai/` are called, and that they run, on synthetic inputs of the structure described in `docs/PICAI_INPUTS.md`. It generates synthetic patient-level predictions with the class counts of the article's PI-CAI cohorts, builds small calibration tables (2,000 instead of 50,000 replicates), and runs the four scripts in a temporary folder.

```bash
make picai-example                                                   # or:
python3 -I examples/picai_synthetic/run_synthetic_example.py --keep /path/to/new/folder
```

**The inputs and outputs are synthetic.** They are not PI-CAI data, their numbers have no meaning for the article, and they must not be used in place of the PI-CAI results. The site labels (RUMC, PCNN, ZGT) are used only because the scripts expect them. Nothing is written to `data/` or `results/`. With `--keep`, everything stays in the folder given, which is marked `README_SYNTHETIC.txt`.
