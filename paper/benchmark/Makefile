# Driver for the benchmark of tidygensel and gensel against selscan v2.1,
# selscan v3.0.1, rehh and hapbin (rehh and hapbin on the small datasets only).
#
#   make help                     what the targets do
#   make PROFILE=ws all           the subset that fits a 4 core workstation
#   make PROFILE=full all         everything (a cluster node: see plan.md)
#   make DATASETS="chr19" all     one dataset
#   make DRY_RUN=1 all            print what would run
#   make test-pipeline            every runner on selscan's example data
#   make slurm                    write sbatch files into slurm/jobs
#
# Any variable of config.sh can be overridden on the command line or in the
# environment; it is exported to the scripts.

SHELL := /bin/bash
BENCH_DIR := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))

# forward the configuration to the scripts (empty = the config.sh default)
CONFIG_VARS := PROFILE DATASETS TOOLS THREADS REPS STATS PHASINGS MAP_MODE \
  BENCH_WORK TG_LIB REHH_LIB DRY_RUN NICE DECOMPRESS_VCF TIME_LIMIT_S \
  ACC_TRUNC ACC_THREADS GRID_selscan21 GRID_selscan3 GRID_tidygensel \
  GRID_gensel GRID_rehh GRID_hapbin SELSCAN21_TAG RUN_SELSCAN203 HAPBIN_FORMAT \
  REHH_VCF_READER BUILD_JOBS SMALL_DATASETS TIME_LIMIT_rehh TIME_LIMIT_hapbin \
  GENSEL GENSEL_REF GENSEL_SRC GENSEL_CORE_DIR REPS_gensel \
  PIN_CPUS_1 PIN_CPUS_2 PIN_CPUS_4 PIN_CPUS_8 PIN_CPUS_16 PIN_OMP_BIND
export $(CONFIG_VARS)

# the directories, read back from config.sh so that there is one definition
CONFIG := $(shell bash $(BENCH_DIR)/lib/dump_config.sh)
getcfg = $(patsubst $(1)=%,%,$(filter $(1)=%,$(CONFIG)))
WORK := $(call getcfg,BENCH_WORK)
FILT := $(call getcfg,FILT_DIR)
SIM := $(call getcfg,SIM_DIR)
RES := $(call getcfg,RES_DIR)
STAMP := $(WORK)/stamps

RSCRIPT ?= Rscript
PYTHON ?= python3

.PHONY: help all download tools filter map simulate selscan gensel hapbin rehh \
        tidygensel tidygensel-build accuracy compare tables extension mean-extension \
        clean distclean slurm selftest check datasets test-pipeline

help:
	@sed -n '1,14p' $(BENCH_DIR)/Makefile
	@echo
	@echo "Stages:  download tools simulate filter map  (inputs)"
	@echo "         selscan gensel hapbin rehh tidygensel  (timed runs)"
	@echo "         accuracy compare tables             (results)"
	@echo "Other:   all test-pipeline selftest check slurm clean distclean datasets"
	@echo
	@echo "Current profile: $(or $(PROFILE),ws); work directory: $(WORK)"
	@$(MAKE) -s datasets

datasets:
	@echo "Datasets of this profile:"
	@bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; dataset_rows | cut -f1,2,6,7 | column -t'
	@echo "Cells per tool:"
	@bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; \
	  for t in $$TOOLS; do v=GRID_$$t; printf "  %-11s %-16s %4d cells x %s repeats\n" $$t "$${!v:-full}" "$$(grid_cells $$t | wc -l)" "$$(reps_of $$t)"; done'

all: download tools simulate filter map selscan gensel hapbin rehh tidygensel accuracy compare tables

# ---------------------------------------------------------------- the inputs
download: $(STAMP)/download
$(STAMP)/download:
	@mkdir -p $(STAMP)
	bash $(BENCH_DIR)/01_download.sh all
	@touch $@

tools: $(STAMP)/tools
$(STAMP)/tools:
	@mkdir -p $(STAMP)
	bash $(BENCH_DIR)/01b_build_tools.sh all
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
	  export BENCH_DATASETS="$$(dataset_rows | awk -F"\t" "\$$2 == \"real\" || \$$2 == \"region\" { print \$$1 }" | tr "\n" " ")"; \
	  $(RSCRIPT) $(BENCH_DIR)/03_genetic_map.R --all'
	@touch $@

INPUTS := $(STAMP)/map $(STAMP)/simulate $(STAMP)/tools

# -------------------------------------------------------------- timed runs
selscan: $(INPUTS)
	bash $(BENCH_DIR)/05_run_selscan.sh $(DATASETS)

gensel: $(INPUTS)
	bash $(BENCH_DIR)/05d_run_gensel.sh $(DATASETS)

hapbin: $(INPUTS)
	bash $(BENCH_DIR)/05b_run_hapbin.sh $(DATASETS)

rehh: $(INPUTS)
	$(RSCRIPT) $(BENCH_DIR)/05c_run_rehh.R $(DATASETS)

tidygensel: $(INPUTS)
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R all $(DATASETS)

tidygensel-build: $(INPUTS)
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R build $(DATASETS)

# ------------------------------------------------------------------ results
# the untimed runs of the accuracy comparison (without --trunc-ok), then 07
accuracy:
	bash $(BENCH_DIR)/05_run_selscan.sh --accuracy $(DATASETS)
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R accuracy $(DATASETS)

compare:
	$(RSCRIPT) $(BENCH_DIR)/07_compare_outputs.R

tables:
	$(RSCRIPT) $(BENCH_DIR)/08_tables.R

extension: $(INPUTS)
	bash $(BENCH_DIR)/09_extension.sh

mean-extension: $(INPUTS)
	$(RSCRIPT) $(BENCH_DIR)/09b_mean_extension.R datasets $(DATASETS)

# whole workflows from the VCF (WF_DATASET, default chr19): iHS and nSL in
# each population, XP-EHH between every pair of continental groups
workflows:
	bash $(BENCH_DIR)/10_workflows.sh all
	$(RSCRIPT) $(BENCH_DIR)/10c_workflow_tables.R

# ------------------------------------------------------------------ checking
check:
	for f in 01_download.sh 01b_build_tools.sh 02_filter.sh 05_run_selscan.sh \
	  05b_run_hapbin.sh 05d_run_gensel.sh 09_extension.sh 10_workflows.sh lib/common.sh lib/impute.sh lib/run_timed.sh lib/dump_config.sh; do \
	  bash -n $(BENCH_DIR)/$$f || exit 1; \
	done
	$(PYTHON) -m py_compile $(BENCH_DIR)/04_simulate.py
	for f in 00_example_data.R 03_genetic_map.R 05c_run_rehh.R 06_run_tidygensel.R \
	  07_compare_outputs.R 08_tables.R 09b_mean_extension.R 10b_workflow_tidygensel.R \
	  10c_workflow_tables.R lib/bench.R lib/phased_vcf.R lib/scan_call.R; do \
	  $(RSCRIPT) -e 'invisible(parse("'$(BENCH_DIR)'/'$$f'"))' || exit 1; \
	done
	@echo "syntax OK"

# tidygensel alone on tiny data (selscan's example data, from an inputs.rds
# written by data-raw/selscan/prepare_inputs.R)
selftest:
	@test -n "$(SELFTEST_INPUTS)" || { echo "set SELFTEST_INPUTS=<inputs.rds>"; exit 1; }
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R self-test $(SELFTEST_INPUTS) $(WORK)/selftest

# Every runner, the accuracy comparison and the tables on selscan's example
# data (two tiny datasets, profile "test"): a few minutes, no downloads, no
# bcftools. Needs the tools (make tools) and an installed tidygensel (TG_LIB).
test-pipeline: export PROFILE = test
test-pipeline: export GRID_selscan21 = full
test-pipeline: export GRID_rehh = full
test-pipeline: export GRID_hapbin = full
test-pipeline: export GRID_gensel = full
test-pipeline: export SMALL_DATASETS = example example_xp
test-pipeline: export THREADS = 1 2
test-pipeline: export REPS = 2
test-pipeline: export TIME_LIMIT_S = 900
test-pipeline: $(STAMP)/tools
	bash $(BENCH_DIR)/01_download.sh selscan
	$(RSCRIPT) $(BENCH_DIR)/00_example_data.R
	bash $(BENCH_DIR)/05_run_selscan.sh
	bash $(BENCH_DIR)/05_run_selscan.sh --accuracy
	bash $(BENCH_DIR)/05b_run_hapbin.sh
	$(RSCRIPT) $(BENCH_DIR)/05c_run_rehh.R
	bash $(BENCH_DIR)/05d_run_gensel.sh
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R all
	$(RSCRIPT) $(BENCH_DIR)/06_run_tidygensel.R accuracy
	$(RSCRIPT) $(BENCH_DIR)/07_compare_outputs.R
	$(RSCRIPT) $(BENCH_DIR)/08_tables.R

# -------------------------------------------------------------------- SLURM
# One job per (tool, dataset, statistic): the runs are independent, so the
# wall clock is the longest job instead of the sum, and no job gets near the
# 48 h limit except the runs the cap is there for (plan.md section 7.3). The
# gen_tibbles and the hapbin inputs must exist first (tidygensel-build, and one
# hapbin job per dataset prepares its own).
slurm:
	@mkdir -p $(BENCH_DIR)/slurm/jobs
	bash -c '. $(BENCH_DIR)/config.sh; . $(BENCH_DIR)/lib/common.sh; \
	  for tool in $$TOOLS; do \
	    grid_cells $$tool | cut -f1,2 | awk "!seen[\$$0]++" | \
	    while IFS=$$(printf "\t") read -r name stat; do \
	      mem=64G; \
	      if [ $$tool = rehh ] && [ "$$GRID_rehh" != small ]; then mem=500G; fi; \
	      out=$(BENCH_DIR)/slurm/jobs/$$tool.$$name.$$stat.sbatch; \
	      sed -e "s|@JOBNAME@|$$tool.$$name.$$stat|g" \
	          -e "s|@DATASET@|$$name|g" -e "s|@TOOL@|$$tool|g" \
	          -e "s|@STAT@|$$stat|g" -e "s|@BENCH_DIR@|$(BENCH_DIR)|g" \
	          -e "s|@PROFILE@|$${PROFILE}|g" -e "s|@THREADS@|$$THREADS|g" \
	          -e "s|@MEM@|$$mem|g" \
	          $(BENCH_DIR)/slurm/job.sbatch.tmpl > $$out; \
	      echo "wrote $$out"; \
	    done; \
	  done'
	@echo "submit with: for f in $(BENCH_DIR)/slurm/jobs/*.sbatch; do sbatch \$$f; done"
	@echo "(first: make tools filter map simulate tidygensel-build)"

# ------------------------------------------------------------------ cleaning
clean:          # results only; keeps the downloaded and filtered data
	rm -rf $(RES) $(STAMP)/selscan $(STAMP)/tidygensel

distclean:      # everything, including the downloads
	rm -rf $(WORK)
