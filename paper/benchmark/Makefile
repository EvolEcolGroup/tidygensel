# Driver for the tidygensel / selscan benchmark.
#
#   make help                     what the targets do
#   make PROFILE=ws all           the subset that fits a 4 core workstation
#   make PROFILE=full all         everything (a cluster node: see plan.md)
#   make DATASETS="chr19" all     one dataset
#   make DRY_RUN=1 all            print what would run
#   make slurm                    write sbatch files into slurm/jobs
#
# Any variable of config.sh can be overridden on the command line; it is
# exported to the scripts.

SHELL := /bin/bash
BENCH_DIR := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))

# variables forwarded to config.sh (empty ones keep the config.sh default)
PROFILE ?=
DATASETS ?=
THREADS ?=
REPS ?=
STATS ?=
PHASINGS ?=
MAP_MODE ?=
BENCH_WORK ?=
TG_LIB ?=
DRY_RUN ?=
NICE ?=
DECOMPRESS_VCF ?=
export PROFILE DATASETS THREADS REPS STATS PHASINGS MAP_MODE BENCH_WORK
export TG_LIB DRY_RUN NICE DECOMPRESS_VCF

# the directories, read back from config.sh so that there is one definition
CONFIG := $(shell bash $(BENCH_DIR)/lib/dump_config.sh)
getcfg = $(patsubst $(1)=%,%,$(filter $(1)=%,$(CONFIG)))
WORK := $(call getcfg,BENCH_WORK)
FILT := $(call getcfg,FILT_DIR)
SIM := $(call getcfg,SIM_DIR)
RES := $(call getcfg,RES_DIR)
GT := $(call getcfg,GT_DIR)
STAMP := $(WORK)/stamps

RSCRIPT ?= Rscript
PYTHON ?= python3

.PHONY: help all download filter map simulate selscan tidygensel compare \
        tables clean distclean slurm selftest check datasets

help:
	@sed -n '1,20p' $(BENCH_DIR)/Makefile
	@echo
	@echo "Targets: download filter map simulate selscan tidygensel compare tables"
	@echo "         all selftest check slurm clean distclean datasets"
	@echo
	@echo "Current profile: $(or $(PROFILE),ws); work directory: $(WORK)"
	@$(MAKE) -s datasets

datasets:
	@echo "Datasets of this profile:"
	@bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; dataset_rows | cut -f1,2,6,7 | column -t'

all: download simulate filter map selscan tidygensel compare tables

# ---------------------------------------------------------------- the stages
download: $(STAMP)/download
$(STAMP)/download:
	@mkdir -p $(STAMP)
	bash $(BENCH_DIR)/01_download.sh all
	@touch $@

filter: $(STAMP)/filter
$(STAMP)/filter: $(STAMP)/download
	@mkdir -p $(STAMP)
	bash $(BENCH_DIR)/02_filter.sh $(DATASETS)
	@touch $@

# The simulations write their own filtered VCF, map and site list, so they do
# not go through 02/03.
simulate: $(STAMP)/simulate
$(STAMP)/simulate:
	@mkdir -p $(STAMP)
	bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; \
	  for name in $$(dataset_rows | awk -F"\t" "\$$2 == \"sim\" { print \$$1 }"); do \
	    case $$name in \
	      sim_sweep)   args="sweep --name sim_sweep" ;; \
	      sim_neutral) args="neutral --name sim_neutral" ;; \
	      scale_*)     n=$${name#scale_}; n=$${n%k}; \
	                   args="scale --haplotypes $$((n * 1000)) --name $$name" ;; \
	      *) echo "unknown simulated dataset $$name"; exit 1 ;; \
	    esac; \
	    if [ -s "$(FILT)/$$name.vcf.gz" ]; then echo "have $$name"; continue; fi; \
	    $(PYTHON) -I $(BENCH_DIR)/04_simulate.py $$args \
	      --out-dir "$(FILT)" --raw-dir "$(SIM)" --maf "$$P_MAF" \
	      --io-threads "$$IO_THREADS" --seed "$$SIM_SEED"; \
	  done'
	@touch $@

map: $(STAMP)/map
$(STAMP)/map: $(STAMP)/filter
	@mkdir -p $(STAMP)
	bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; \
	  export FILT_DIR RAW_DIR GMAP_SOURCE; \
	  export BENCH_DATASETS="$$(dataset_rows | awk -F"\t" "\$$2 == \"real\" { print \$$1 }" | tr "\n" " ")"; \
	  $(RSCRIPT) $(BENCH_DIR)/03_genetic_map.R --all'
	@touch $@

selscan: $(STAMP)/map $(STAMP)/simulate
	bash $(BENCH_DIR)/05_run_selscan.sh $(DATASETS)

tidygensel: $(STAMP)/map $(STAMP)/simulate
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R all $(DATASETS)

compare:
	$(RSCRIPT) $(BENCH_DIR)/07_compare_outputs.R

tables:
	$(RSCRIPT) $(BENCH_DIR)/08_tables.R

# ------------------------------------------------------------------ checking
# Syntax check everything, and run the tidygensel pipeline on tiny data
# (selscan's example dataset). SELFTEST_INPUTS must point at an inputs.rds
# written by data-raw/selscan/prepare_inputs.R.
check:
	bash -n $(BENCH_DIR)/01_download.sh
	bash -n $(BENCH_DIR)/02_filter.sh
	bash -n $(BENCH_DIR)/05_run_selscan.sh
	bash -n $(BENCH_DIR)/lib/common.sh
	bash -n $(BENCH_DIR)/lib/run_timed.sh
	bash -n $(BENCH_DIR)/lib/dump_config.sh
	$(PYTHON) -m py_compile $(BENCH_DIR)/04_simulate.py
	for f in 03_genetic_map.R 06_run_tidygensel.R 07_compare_outputs.R 08_tables.R; do \
	  $(RSCRIPT) -e 'invisible(parse("'$(BENCH_DIR)'/'$$f'"))' || exit 1; \
	done
	@echo "syntax OK"

selftest:
	@test -n "$(SELFTEST_INPUTS)" || { echo "set SELFTEST_INPUTS=<inputs.rds>"; exit 1; }
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R self-test $(SELFTEST_INPUTS) $(WORK)/selftest

# -------------------------------------------------------------------- SLURM
# One job per (dataset, tool): the long runs are independent, so they can all
# be queued at once. Edit slurm/job.sbatch.tmpl for your site.
# One job per (dataset, tool, statistic): the runs are independent, so the
# wall clock is the longest job instead of the sum, and no single job gets
# near the 48 h limit (see plan.md section 7.3).
slurm:
	@mkdir -p $(BENCH_DIR)/slurm/jobs
	bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; \
	  for name in $$(dataset_names); do \
	    for stat in $$STATS; do \
	      dataset_has_stat $$name $$stat || continue; \
	      for tool in selscan tidygensel; do \
	        out=$(BENCH_DIR)/slurm/jobs/$$tool.$$name.$$stat.sbatch; \
	        sed -e "s|@JOBNAME@|$$tool.$$name.$$stat|g" \
	            -e "s|@DATASET@|$$name|g" \
	            -e "s|@TOOL@|$$tool|g" \
	            -e "s|@STAT@|$$stat|g" \
	            -e "s|@BENCH_DIR@|$(BENCH_DIR)|g" \
	            -e "s|@PROFILE@|$${PROFILE}|g" \
	            -e "s|@REPS@|$${REPS}|g" \
	            -e "s|@THREADS@|$$THREADS|g" \
	            $(BENCH_DIR)/slurm/job.sbatch.tmpl > $$out; \
	        echo "wrote $$out"; \
	      done; \
	    done; \
	  done'
	@echo "submit with: for f in $(BENCH_DIR)/slurm/jobs/*.sbatch; do sbatch \$$f; done"
	@echo "(the gen_tibbles must exist first: make tidygensel-build)"

tidygensel-build: $(STAMP)/map $(STAMP)/simulate
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R build $(DATASETS)

# ------------------------------------------------------------------ cleaning
clean:          # results only; keeps the downloaded and filtered data
	rm -rf $(RES) $(STAMP)/selscan $(STAMP)/tidygensel

distclean:      # everything, including the downloads
	rm -rf $(WORK)
