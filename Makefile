# ------------------------------------------------------------------------------
# One-command entry points. Run `make` to list them.
#
# Long runs are best started in the background, e.g.
#   nohup make simulations > simulations.out 2>&1 &
#
# Set MAX_JOBS to cap the number of concurrent R processes, e.g.
#   make simulations MAX_JOBS=32
# ------------------------------------------------------------------------------

SIM_CONFIG      ?= config/simulation_paper.sh
ANALYSIS_CONFIG ?= config/analysis_paper.sh
MAX_JOBS        ?=
export MAX_JOBS

.PHONY: help install data quick-test simulations simulation-figures analysis analysis-figures all clean-temp

help:
	@echo "make install             install R packages (renv.lock)"
	@echo "make data                download the spike-train data from Zenodo into data/"
	@echo "make quick-test          smoke test: one simulation setting, tiny n (~5-10 min on 4 cores)"
	@echo "make simulations         Section 5: all settings, fits, and Figures 1-2"
	@echo "make simulation-figures  redraw the Section 5 figures from saved results"
	@echo "make analysis            Section 6: fit every mouse in both strata (needs the data: make data)"
	@echo "make analysis-figures    draw the Section 6 figures (Figures 4-5, S2-S5) from saved results"
	@echo "make all                 simulations + analysis + all figures"
	@echo ""
	@echo "Settings: SIM_CONFIG=$(SIM_CONFIG)  ANALYSIS_CONFIG=$(ANALYSIS_CONFIG)"

install:
	Rscript install/install_packages.R

# spike-train data (Zwang et al., 2025), doi:10.5281/zenodo.22924735, CC BY 4.0
DATA_URL   = https://zenodo.org/records/22924735/files
DATA_FILES = Tau1_t10_data.rda Tau2_t10_data.rda Tau3_t10_data.rda WT1_t10_data.rda WT2_t10_data.rda WT3_t10_data.rda Brain_Region.RData

data:
	@for f in $(DATA_FILES); do \
	  if [ -f data/$$f ]; then echo "data/$$f already present"; \
	  else echo "downloading $$f"; curl -fL --retry 3 -o data/$$f "$(DATA_URL)/$$f?download=1" || exit 1; fi; \
	done

quick-test:
	./scripts_exec/run_simulations.sh config/simulation_quick.sh

simulations:
	./scripts_exec/run_simulations.sh $(SIM_CONFIG)

simulation-figures:
	bash -c 'source $(SIM_CONFIG) && Rscript scripts_figures/simulation_figures.R $$n_large $${rep_ids[$${#rep_ids[@]}-1]} $$method'

analysis:
	./scripts_exec/run_data_analysis.sh $(ANALYSIS_CONFIG)

analysis-figures:
	bash -c 'source $(ANALYSIS_CONFIG) && Rscript scripts_figures/data_analysis_figures.R mice_results/$$experiment_folder/$${y_c_structure}_bw_$${y_c_bandwidth#*.}_min_$$(printf "%.2f" $${min_connect_pcts[0]} | cut -d. -f2)/$${method}_$$region $$time_scale'

all: simulations analysis analysis-figures

clean-temp:
	rm -rf temp_data
