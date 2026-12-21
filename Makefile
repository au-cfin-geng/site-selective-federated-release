# Entry points. Run from the repository root. Variables: PY (Python with the pinned packages), WORKERS (processes),
# RESULTS (output folder; default results/), DATA (folder with the inputs that are not distributed; default data/).
# Results do not depend on WORKERS: every simulation cell has its own seed.
PY ?= python3
WORKERS ?= 10
RESULTS ?= $(CURDIR)/results
DATA ?= $(CURDIR)/data
export SITECAL_RESULTS := $(abspath $(RESULTS))
export SITECAL_DATA := $(abspath $(DATA))
export PYTHON := $(PY)
RUN = $(PY) -I

.PHONY: help install test smoke-test check-inputs picai-example reproduce protocol1 protocol2 picai-tables margins profiles exploratory analysis verify-r2 compare

help:
	@echo "make install        install the pinned dependencies and this package (editable)"
	@echo "make test           unit tests (seconds)"
	@echo "make smoke-test     unit tests and a reduced end-to-end run of the library (about 1 minute)"
	@echo "make check-inputs   which inputs that are not distributed are present (UCI Heart Disease files, PI-CAI statistics)"
	@echo "make picai-example  the PI-CAI scripts on synthetic inputs (demonstration only, not PI-CAI results; under 1 minute)"
	@echo "make reproduce      every simulation with the published settings, then the analysis (about 5.5 hours with WORKERS=10)"
	@echo "                    steps: protocol1 protocol2 picai-tables margins profiles exploratory analysis"
	@echo "make analysis       summaries, tables, figures and checks from the results in RESULTS (about 1 minute)"
	@echo "make compare REFERENCE=<folder>   compare the results in RESULTS with another results folder"

install:
	$(PY) -m pip install -r requirements.txt
	$(PY) -m pip install --no-deps -e .

test:
	$(RUN) tests/test_holm.py
	$(RUN) tests/test_core_dgp.py

smoke-test: test
	$(RUN) scripts/smoke_test.py

check-inputs:
	$(RUN) scripts/check_inputs.py

picai-example:
	$(RUN) examples/picai_synthetic/run_synthetic_example.py

reproduce: protocol1 protocol2 picai-tables margins profiles exploratory analysis

# Protocol 1: calibration tables, heart-disease example, single-site validity, family-wise error, policy benchmark
# (needs the UCI Heart Disease files: data/heart_disease/README.md)
protocol1:
	$(RUN) scripts/check_inputs.py --require heart
	$(RUN) experiments/protocol1/run_e1_tables.py $(WORKERS)
	$(RUN) experiments/heart_disease/run_e5_heart.py plasmode
	$(RUN) experiments/heart_disease/run_e5_heart.py main
	$(RUN) experiments/protocol1/run_e2_validity.py $(WORKERS)
	$(RUN) experiments/protocol1/run_e3_family.py $(WORKERS)
	$(RUN) experiments/protocol1/run_e4_benchmark.py $(WORKERS)
	$(RUN) experiments/heart_disease/run_e5_heart.py resplits

# Protocol 2: additional simulation studies (replays of Protocol 1 streams, margins, misspecification, families, components)
protocol2:
	bash experiments/protocol2/run_all_e7.sh $(WORKERS)
	$(RUN) experiments/heart_disease/run_e7_heart_chol.py

# Calibration table for the design of the complete PI-CAI reserve at RUMC (32/76; design counts only, no PI-CAI data).
# Built after Protocol 2, as in the original runs: Protocol 2's table diagnostics cover the 13 designs of Protocol 1.
picai-tables:
	$(RUN) experiments/protocol1/build_full_reserve_tables.py

# critical margins of the calibrated procedures for the PI-CAI centres (skipped without the PI-CAI statistics)
margins:
	$(RUN) experiments/critical_margins/run_k6_critical_margins.py $(WORKERS)

# Protocols 4 and 5: site evidence profiles, full-procedure checks and parameter sensitivity
profiles:
	$(RUN) experiments/site_profiles/run_site_evidence_profiles.py $(WORKERS)
	$(RUN) experiments/site_profiles/run_fig3_checks_and_sensitivity.py $(WORKERS)

# Protocols 6 and 7 (exploratory) and the independent recomputation of the headline tail error
exploratory:
	$(RUN) experiments/exploratory/run_tail_mechanism.py $(WORKERS)
	$(RUN) experiments/exploratory/run_slope_series.py check
	$(RUN) experiments/exploratory/run_slope_series.py $(WORKERS)
	$(RUN) experiments/exploratory/independent_headline_check.py

# results -> summaries, tables, figures, reported numbers (order matters); PI-CAI parts are skipped without their inputs
analysis:
	$(RUN) scripts/check_inputs.py --require results
	$(RUN) analysis/analyze_e2_e3.py
	$(RUN) analysis/analyze_e4.py
	$(RUN) analysis/analyze_e7.py
	$(RUN) analysis/analyze_slope_series.py
	$(RUN) analysis/calc_s11_s12_translation.py
	$(RUN) analysis/check_protocol_criteria.py
	$(RUN) analysis/make_s5_s7_tables.py
	$(RUN) analysis/make_protocol2_tables.py
	$(RUN) analysis/make_case_table.py
	$(RUN) analysis/make_main_tables.py
	$(RUN) analysis/make_supplement_tables.py
	$(RUN) analysis/make_fig2_events.py
	$(RUN) analysis/make_fig3_site_evidence.py
	$(RUN) analysis/check_reported_numbers.py
	$(RUN) analysis/check_table_diagnostics.py
	$(RUN) analysis/calc_table_s2_correlation_measures.py
	$(RUN) analysis/verify_r2_reported_claims.py

# check of the statements corrected in the revised article (also run at the end of `analysis`)
verify-r2:
	$(RUN) analysis/verify_r2_reported_claims.py

compare:
	@test -n "$(REFERENCE)" || { echo "usage: make compare REFERENCE=<results folder to compare with>"; exit 2; }
	$(RUN) scripts/compare_results.py --reference "$(REFERENCE)"
