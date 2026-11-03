# Benchmark plan: tidygensel against selscan v3.0.1

A replication of the benchmark of the selscan 2.1 paper (Rahman, Smith &
Szpiech 2025, *Mol Biol Evol* 42(11): msaf275), with tidygensel in the place
of the tools compared there. Same datasets, same filters, same parameters,
same metrics, so that our numbers can be read next to their Tables 2-6 and
Figure 3.

Everything is in `paper/benchmark/` (excluded from the R package build by
`^paper$` in `.Rbuildignore`). Nothing has been run: this directory holds the
design and the scripts.

**One piece is missing.** tidypopgen cannot yet read a phased VCF into a
phased `gen_tibble`, so `lib/phased_vcf.R::read_phased_vcf_stub()` stops with
an explicit message. Every other part of the pipeline is written, and tested
on small data (section 9). When the importer lands, replacing the body of
that one function is the only change needed.

---

## 1. What is measured

For each dataset, statistic and number of threads:

| metric | selscan v3.0.1 | tidygensel |
|---|---|---|
| wall clock, total | `/usr/bin/time -v`, whole process | `/usr/bin/time -v`, whole `Rscript` |
| wall clock, scan only | its log: `Program took` − `Input file loaded in` | the `loci_*()` call, without `gt_load()` |
| input preparation | included in every run (it re-parses the VCF each time) | once per dataset, timed separately (`stat = "build"`) |
| peak memory | `/usr/bin/time -v` maximum RSS | the same, plus the anonymous/file-backed split |
| loci scored | lines of the `.out` file | rows with `status == "ok"` |

Two timing conventions are reported because the tools differ in kind.
selscan parses a text VCF on every run (over half the time, for some of these
datasets, by the paper's own account). tidygensel works on the file-backed
matrix of a `gen_tibble` that already exists, as it would in a session where
the data are read once and several statistics computed. Reporting *total* and
*scan only*, and giving the build time separately, lets the reader count the
I/O whichever way they prefer; the headline comparison should be total
against total plus one build, and scan against scan.

Peak memory needs the same care. tidygensel reads the genotypes through a
memory map, so its maximum RSS counts page cache that the kernel can drop at
any time: on chr6 it can approach the 15 GB of the backing file while the
scan genuinely needs a few hundred MB. `lib/common.sh` therefore samples
`/proc/<pid>/status` over the whole process tree and records `RssAnon` and
`RssFile` separately; both go into the tables. selscan holds everything in
anonymous memory, so for it the two agree.

Repeats: `REPS` runs per cell (default 3). The first warms the page cache and
is dropped when there are at least three; the tables give the minimum and the
median of the rest.

---

## 2. Datasets

### 2.1 Real data: 1000 Genomes, GRCh38, phased

The paper uses 3,202 individuals for chr19 and chr6 and 2,504 for chr10 and
chr1, citing Lowy-Gallego et al. (2019) and "1000 genomes GRCh38 phase III
project (release 20130502)". Those two descriptions point at two different
public releases, and the GRCh37→GRCh38 lift-over of release 20130502 has been
withdrawn by the archive. The exact pair that matches the paper's sample
counts is (see open question Q1):

| dataset | release | URL |
|---|---|---|
| chr19, chr6 (3,202 individuals, 6,404 haplotypes) | 1000 Genomes 30x high coverage, SNV+INDEL+SV phased panel, 2022-04-22 (SHAPEIT2-duohmm; 2,504 unrelated + 698 relatives) | `ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr{6,19}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` |
| chr10, chr1 (2,504 individuals, 5,008 haplotypes) | phase 3 re-called and phased directly on GRCh38 (Lowy-Gallego et al. 2019), 2019-03-12 release, 2,548 samples | `.../data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr{1,10}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz` |
| sample lists | phase 3 panel (2,504 unrelated, with population codes, so CEU and CHB) | `.../release/20130502/integrated_call_samples_v3.20130502.ALL.panel` |
| pedigree of the 3,202 | | `.../data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt` |

The 2019 release holds 2,548 samples; `02_filter.sh` subsets it to the 2,504
unrelated phase 3 samples of the panel file, which reproduces the paper's
count and its CEU (99) / CHB (103) subsets. An alternative release
(`20201028_3202_phased`, the 2020 NYGC panel) is one line away in
`01_download.sh`.

Download sizes: chr19 684 MB, chr6 1.7 GB, chr10 641 MB, chr1 1.0 GB, plus
indices, panels and maps: **about 4.1 GB**.

### 2.2 Filters

As in the paper ("filtered using vcftools and bcftools to retain phased,
biallelic SNPs without any missing values"), in one `bcftools` pipeline
(`02_filter.sh`):

```
bcftools view -S <samples> -m2 -M2 -v snps -g ^miss -p   # biallelic SNPs,
  | bcftools norm --rm-dup snps                          # no missing data,
  | bcftools +fill-tags -- -t AC,AN,AF                   # all phased,
  | bcftools view [-c 1:minor]                           # (XP only)
  | bcftools annotate --set-id '%CHROM\_%POS'            # unique IDs
```

* `-g ^miss` drops a site if any genotype is missing, `-p` if any genotype is
  unphased. Both tools need complete, phased data.
* `--rm-dup snps` removes duplicated positions. This is not in the paper but
  is needed for a like-for-like comparison: selscan v3 silently drops
  duplicated positions and tidygensel refuses them.
* `--set-id` gives every site the name `<chrom>_<pos>`, which is what the map
  file, the `gen_tibble` loci table and the comparison all key on. The source
  VCFs have `.` in the ID column for many sites.
* **MAF 0.05 is not applied here.** Both tools apply it internally (`--maf`
  and `maf =`), as in the paper. The number of sites that pass it is
  recorded for Table 1.
* Cross-population: both VCFs must hold the same loci (selscan reads them
  together). The script filters CEU+CHB pooled, keeps the sites that
  segregate in the pooled sample ("sites present in both populations") and
  writes the two per-population VCFs from that common site list.

Expected counts (the paper's Table 1): chr19 1.5 M sites / 0.2 M with
MAF ≥ 0.05; chr10 3.8 M / 0.35 M; chr6 4.8 M / 0.46 M; chr1 6.2 M / 0.53 M;
CEU+CHB chr1 4.8 M (Table 5) with no MAF filter. `02_filter.sh` records what
it actually gets in `filtered/sites.tsv`, and `08_tables.R` prints it as our
Table 1; differences from the paper are themselves a result worth reporting.

Filtered VCFs stay bgzipped (about 3 GB in all). selscan reads `.gz`
transparently but inflates it on every run, which inflates its "input loaded"
time; the paper used plain VCFs. `DECOMPRESS_VCF=1` keeps uncompressed copies
for the timed runs, which needs about **180 GB** more disk (chr6 alone is
61 GB), so it is off by default. Whichever is used, it is the same file for
every repeat, and the load time is reported separately.

### 2.3 Genetic map

iHS, iHH12 and XP-EHH integrate over genetic distance; nSL and XP-nSL do not.
The paper's own command lines use `--pmap` (physical positions as the genetic
map), so strictly speaking it uses no genetic map at all (open question Q2).
The benchmark supports both:

* `MAP_MODE=genetic` (default): a GRCh38 map interpolated onto the variant
  positions, which is what a real analysis does. Source: the Beagle PLINK
  GRCh38 maps (`bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip`,
  one `.map` per chromosome: chr, id, cM, bp), or the SHAPEIT4 b38 maps
  (`github.com/odelaneau/shapeit4/raw/master/maps/genetic_maps.b38.tar.gz`)
  with `GMAP_SOURCE=shapeit`; both are supported by `03_genetic_map.R` and
  give the same result on a test map.
  Interpolation: linear in bp between the map's anchors (a constant rate
  inside each interval, which is the map's own assumption); variants outside
  the anchor range are extrapolated at the chromosome's average rate rather
  than held constant, because a constant value would give neighbouring loci a
  genetic distance of 0 and every core there an integral of 0. The result is
  forced non-decreasing (both tools require it) and shifted to start at 0.
  The same `<dataset>.map` file is given to selscan with `--map` and read by
  `06_run_tidygensel.R` into the `genetic_dist` column, so the two integrate
  over *exactly* the same distances.
* `MAP_MODE=physical`: selscan `--pmap` and tidygensel `map = "physical"`,
  reproducing the paper's command lines. **Caution:** with `--pmap` selscan
  uses position/10^6 as the genetic position while tidygensel uses the
  position in bp, so the integrals (`ihh1`, `ihh0`, `ihh_a`, `ihh_b`,
  `ihh12`) differ by exactly 10^6 and the scores, being ratios, do not.
  `07_compare_outputs.R` undoes this before comparing.

### 2.4 Simulations (`04_simulate.py`, msprime)

| dataset | parameters | source in the paper |
|---|---|---|
| `sim_sweep` | L = 10 Mb, Ne = 5,000, mu = 1e-7, r = 1e-9, beneficial allele at L/2 from 0.1 to 0.9, s = 0.25, dt = 1e-6, 10,000 individuals | section 2.5 |
| `sim_neutral` | mu = r = 1e-8, 5,000 individuals, L = 1 Gb (Table 1's "1 B"; see Q3), Ne = 10,000 | Table 1 |
| `scale_10k … scale_500k` | the neutral recipe at 10K, 50K, 100K, 500K haplotypes, L = 10 Mb (see Q4) | Table 6, Figure 3 |

`msprime.SweepGenicSelection(position, start_frequency, end_frequency, s, dt)`
followed by `StandardCoalescent()` is exactly the paper's description. The
neutral 1 Gb simulation is run in independent 100 Mb pieces that are
concatenated into one "chromosome": a single 1 Gb ancestry simulation with
10,000 samples is far more expensive than the benchmark needs, and each piece
has the same LD structure (the joins behave like unlinked positions and
affect a handful of cores each). The pieces are written with tskit's VCF
writer and then put through the *same* `bcftools` filter as the real data, so
the two paths differ in nothing but the origin of the genotypes. A constant
recombination rate makes the map exact: genetic position = 100·r·pos cM.

Sizes: `sim_neutral` segregates about 3.9 M sites in 10,000 haplotypes
(about 1.2 M with MAF ≥ 0.05, which is what Table 1 reports), so its
uncompressed VCF is about 78 GB; it is written bgzipped (about 8 GB), filtered
and the raw copy deleted, with one uncompressed 100 Mb piece (about 8 GB) on
disk at a time. The sweep simulation is about 0.2 M sites × 20,000
haplotypes.

### 2.5 Summary of the datasets

`datasets.tsv` is the registry (name, kind, release, chromosome, samples,
statistics, profile). `profile` marks which datasets the 4-core workstation
can take (section 7).

---

## 3. Statistics and parameters

All five statistics, phased and unphased (iHH12 is phased only):
iHS, nSL, iHH12, XP-EHH, XP-nSL, and the same with selscan's `--unphased` /
tidygensel's `phased = FALSE`.

selscan's defaults, which are also the paper's (its section S5): EHH cutoff
0.05, MAF 0.05, max extend 1 Mb, max extend nSL 100 loci, gap scale 20,000,
max gap 200,000, and `--trunc-ok` ("we set `--trunc-ok` to not discard markers
at border"). `config.sh` holds them once and both runners read them from
there, so neither tool can drift from the other.

Single-population statistics pool every individual of the dataset, as the
paper does deliberately ("we intentionally combine samples across populations
in order to evaluate a large-sample scenario"). Cross-population statistics
use CEU (99) against CHB (103) on chromosome 1.

Threads: 1, 4 and 16 by default on a node (`THREADS="1 4 16"`), 1 and 4 on
the workstation. The paper reports 1 and 16.

---

## 4. Tools and versions

| tool | version | how it is obtained |
|---|---|---|
| selscan | v3.0.1 (Linux binary) | `01_download.sh selscan`, from the GitHub release |
| tidygensel | the commit under test | **installed** with `R CMD INSTALL --library=$TG_LIB`; the runner refuses a `pkgload::load_all()` build, which compiles at -O0 and is 2-3x slower |
| tidypopgen | ≥ 0.4.4.9008 | the same library |
| bcftools / htslib / vcftools / msprime / tskit | `environment.yml` (bcftools 1.21, vcftools 0.1.16, msprime 1.3.3, tskit 0.5.8) | conda |

The paper benchmarked selscan v2.1.1; v3.0.1 is the current release of the
same code line and the one tidygensel is validated against. selscan v2.0.3
(the version whose *rules* tidygensel follows) can be added with
`RUN_SELSCAN2=1`; it is off by default because it is 20-50x slower, which
would dominate the schedule. hapbin and rehh2, the paper's other
competitors, are out of scope here (open question Q11).

---

## 5. Pipeline

| script | what it does |
|---|---|
| `01_download.sh` | VCFs, sample panels, genetic maps, the selscan binary (resumable; `DRY_RUN=1` prints the URLs) |
| `02_filter.sh` | the filters of section 2.2; writes `<name>.vcf.gz`, `<name>.sites.tsv`, `<name>.samples` and the Table 1 counts |
| `03_genetic_map.R` | interpolates the genetic map onto the sites, writes the selscan `.map` |
| `04_simulate.py` | the msprime datasets, filtered the same way, with their map |
| `05_run_selscan.sh` | every (dataset, statistic, phasing, threads, repeat), timed |
| `06_run_tidygensel.R` | `build` (one `gen_tibble` per dataset, timed on its own) and `scan` (each run in a fresh `Rscript` under `/usr/bin/time -v`) |
| `07_compare_outputs.R` | accuracy, section 6 |
| `08_tables.R` | the tables and figures, section 8 |
| `Makefile` | `make PROFILE=ws all`, `make PROFILE=full all`, `make slurm`, `make check`, `make selftest` |
| `lib/common.sh` | the dataset registry, `run_timed` (`/usr/bin/time -v` + the memory sampler), the log parsers |
| `lib/phased_vcf.R` | **the stub**, the `gen_tibble` builder around it, and the haplotype-matrix path used by the self-test |
| `environment.yml` | conda environment (R deliberately not included: tidygensel must be timed against the R it will be used with) |

Results accumulate in `$RES_DIR/timings.tsv` (one row per run) and
`$RES_DIR/accuracy.tsv`, which `08_tables.R` reads. Every script is
restartable: finished work is detected and skipped.

---

## 6. Accuracy

`07_compare_outputs.R` aligns each selscan `.out` with the matching
tidygensel result by locus name and reports:

* the number of loci scored by each, and the two asymmetric differences;
* the fraction of common loci whose values are **identical to the six digits
  selscan prints** (`sprintf("%g", ours)` equals the string in the file) for
  both integrals and the score;
* Pearson and Spearman correlations of the score and the maximum relative
  difference (what the paper's Table 7 reports).

What counts as success is fixed in advance from `DECISIONS.md` section 2,
which is what makes this a test rather than a description:

| statistic | expectation against v3.0.1 | why |
|---|---|---|
| iHS phased | **identical**, same loci | v2 and v3 agree |
| iHH12 phased | **identical**, same loci | |
| XP-EHH, XP-nSL phased | **identical**, same loci | |
| nSL phased | **same loci**, values differ | v3 stops integrating phased nSL at `--cutoff` although nSL has no cutoff; tidygensel follows v2 and the published definition |
| all unphased | correlation only | v3 differs from v2.0.3 in several documented ways (drops cores "with no variation", drops loci as "duplicate positions", different iHS/nSL values) |

Anything else is reported as `FAILURE`. On selscan's example data the script
produces exactly the expected picture (section 9), which is the strongest
evidence available that the comparison is set up correctly.

For the statistics where v3 is known to differ, the paper's own standard
(correlation with v2.0) can be reproduced by setting `RUN_SELSCAN2=1`, which
adds selscan v2.0.3 to the comparison.

---

## 7. Hardware, disk, time

### 7.1 Disk

| | size |
|---|---|
| downloads (4 chromosomes + maps + panels) | 4.1 GB |
| filtered VCFs, bgzipped | ~3 GB |
| simulations (`sim_neutral` dominates; raw deleted after filtering) | ~15 GB, with a ~16 GB transient peak |
| `gen_tibble` backing files, 1 byte per genotype: chr19 4.8, chr10 9.5, chr6 15.4, chr1 15.5, xp_chr1 1.0, sim_sweep 2.2, sim_neutral 19.5, scaling 4 | **72 GB** |
| selscan outputs (all kept) | ~2 GB |
| tidygensel outputs (full tibbles; only the first thread count and repeat are kept) | ~10 GB |
| optional uncompressed VCFs (`DECOMPRESS_VCF=1`) | +180 GB |

**Plan for 120 GB** for the full set, or 300 GB with uncompressed VCFs.

### 7.2 Memory

Neither tool needs much: selscan v3 peaked at 3.7 GB in the paper (and under
1 GB on most datasets), and tidygensel's state is O(number of haplotypes) per
sweep plus the output tibble (about 500 MB for chr1, one row per locus). The
512 GB of the paper's node were for rehh2 (275-734 GB) and selscan v2.0,
which we do not run. **64 GB is comfortable for everything**; the only
unknown is the memory the phased VCF importer will need (open question Q13).

### 7.3 Time

The paper's node (20 cores, 512 GB, RHEL 8) is the reference. From its
Table 2, selscan v3 takes, for *phased iHS only*: chr19 48 min (1 thread) /
9 min (16); chr10 1:50 / 0:13; chr6 4:12 / 0:20; chr1 2:51 / 0:20;
sim_sweep 1:23 / 1:04; sim_neutral 12:37 / 1:16. Unphased runs take roughly
twice as long, nSL and iHH12 are comparable to iHS, and the XP statistics on
CEU/CHB are much cheaper (27 min / 5 min).

The full factorial — 7 datasets × 5 statistics × 2 phasings × 3 thread counts
× 3 repeats — is therefore **of the order of 40 node-days for selscan alone**,
dominated by `sim_neutral` and by the single-threaded runs. That is not
sensible. The intended configuration is:

* one SLURM job per (dataset, tool, statistic), all independent, so that the
  wall clock is the longest job rather than the sum (`make slurm`);
* `REPS=2` and `THREADS="1 16"` for the four largest datasets
  (chr6, chr1, sim_neutral, chr10), `REPS=3` and `THREADS="1 4 16"` for the
  rest;
* this brings selscan to roughly **10 node-days of CPU**, about 2-3 days of
  wall clock with 8 jobs running at once.

tidygensel's side should be much smaller. Its cost is O(haplotypes × loci)
per sweep plus O(haplotypes log haplotypes) per core, independent of how far
EHH extends: extrapolating from the validation data (50 haplotypes × 8,324
loci in 0.04 s), chr19 should be **of the order of a minute** single-threaded
and chr1 a few minutes, i.e. 1-2 node-days for the whole grid. These are
predictions, not results: measuring them is the point of the exercise. The
one tidygensel cost that is not predictable is building each `gen_tibble`
once, which depends on the VCF importer that does not exist yet.

### 7.4 What runs on a 4-core, 15 GB workstation

`PROFILE=ws` selects `chr19`, `xp_chr1`, `sim_sweep`, `scale_10k` and
`scale_50k`: about 12 GB of disk, a few GB of memory, and (with
`THREADS="1 4"`, `REPS=2`) roughly a day and a half of wall clock, dominated
by selscan's single-threaded runs (chr19 ≈ 13 h, sim_sweep ≈ 20 h, xp_chr1
≈ 5 h). Reducing to `STATS="ihs"` or `THREADS=4` brings it to an overnight
run. Use `nice` (the default) if the machine is shared.

chr10, chr6, chr1 and sim_neutral are excluded for **time and disk**, not
memory: a workstation could run them given a week and 120 GB.

---

## 8. Outputs

`08_tables.R` writes Markdown and CSV into `$RES_DIR/tables`, mirroring the
paper:

| ours | the paper's |
|---|---|
| `table1_datasets` | Table 1: individuals, haplotypes, sites, sites with MAF ≥ 0.05 |
| `table2_ihs` | Table 2: phased iHS, time and memory per dataset and thread count |
| `table4_phasing` | Table 4: phased against unphased |
| `table5_xp` | Table 5: XP-EHH and XP-nSL |
| `tableS1_other` | Table S1: nSL, iHH12, XP-nSL |
| `table6_scaling` | Table 6: 10K-500K haplotypes |
| `table7_accuracy` | Table 7: agreement between the tools |
| `figure3_scaling.png` | Figure 3: time and memory against the number of haplotypes |
| `figure5_tradeoff.png` | Figure 5: time against memory on one chromosome |

Each table carries both time conventions (total and scan only) and both
memory conventions (maximum RSS and anonymous), and `runs_summary.csv` keeps
the per-cell minimum, median and repeat count behind them.

A figure the paper does not have, worth adding to ours: scan time against the
number of haplotypes *at a fixed number of loci* and against the number of
loci *at a fixed number of haplotypes*, which is where a PBWT sweep should
separate most visibly from an extend-from-each-core algorithm (the scaling
datasets already give the first axis).

---

## 9. What has been tested

Without downloading data or running a benchmark:

* `make check`: `bash -n` on every shell script, `py_compile` on the
  simulator, `parse()` on every R script.
* `03_genetic_map.R` on a synthetic anchor map in both supported layouts
  (Beagle PLINK and SHAPEIT b38): interpolation, extrapolation beyond both
  ends, monotonicity, identical output from the two layouts.
* `lib/common.sh`'s `run_timed`: measured 211 MB for a process tree whose
  `/usr/bin/time -v` maximum RSS was 206 MB, with the anonymous/file split.
* `06_run_tidygensel.R self-test`: builds phased `gen_tibble`s from selscan's
  example data with `gen_tibble_phased()` and runs all nine
  statistic × phasing combinations through exactly the code the benchmark
  uses (8,324 and 12,920 loci).
* `06_run_tidygensel.R build chr19` against the stub: fails with the intended
  message and still records its row in `timings.tsv`.
* the whole scan → compare → tables chain on that tiny dataset, with selscan
  v3.0.1 run on the same inputs with the benchmark's parameters. The accuracy
  script reproduced exactly the expectations of section 6:

  | statistic | loci | identical to 6 digits | Pearson r |
  |---|---|---|---|
  | iHS phased | 5,574 = 5,574 | 100 % | 1.00000 |
  | iHH12 phased | 5,574 = 5,574 | 100 % | 1.00000 |
  | XP-EHH phased | 12,885 = 12,885 | 100 % | 1.00000 |
  | XP-nSL phased | 12,885 = 12,885 | 100 % | 1.00000 |
  | nSL phased | 5,574 = 5,574 | 7.8 % | 0.99745 |
  | iHS unphased | 5,574 = 5,574 | 39.7 % | 0.87779 |
  | nSL unphased | 5,574 = 5,574 | 59.6 % | 0.97194 |
  | XP-EHH unphased | 5,076 of 12,885 | 26.2 % | 0.99897 |
  | XP-nSL unphased | 5,076 of 12,885 | 24.5 % | 0.99929 |

* `DRY_RUN=1` through `01`, `02` and `05` for every dataset of the full
  profile: the download URLs and the selscan command lines are printed and
  were checked by hand (including `--map` for iHS/iHH12/XP-EHH, no map for
  nSL/XP-nSL, `--pmap` in physical mode, `--unphased`, `--trunc-ok`).

Not tested, for want of the software or the data: `bcftools`/`vcftools`
filtering (neither is installed here), msprime (not installed), the SLURM
submission, and of course anything at full scale.

---

## 10. Open questions

### For the selscan authors (to make the replication exact)

* **Q1.** Which releases exactly? The paper cites Lowy-Gallego et al. (2019)
  *and* "release 20130502"; the lift-over of 20130502 has been withdrawn, and
  the GRCh38 phased call set of Lowy-Gallego has 2,548 samples, not 2,504.
  Which file gives 3,202 individuals for chr19/chr6 — the 2020 or the 2022
  NYGC phased panel?
* **Q2.** The command lines in section S5 use `--pmap`, i.e. no genetic map.
  Were all the iHS, iHH12 and XP-EHH timings produced with physical
  positions? (It barely changes the run time but it changes the values.)
* **Q3.** Table 1's "1 B" sites for the neutral simulation: is this the
  sequence length (1 Gb), as the 1.2 M sites with MAF ≥ 0.05 suggest?
  And what Ne was used (10,000)?
* **Q4.** The scaling simulations "use the same parameters" but have
  11-12 K filtered sites, which 1 Gb cannot give. What sequence length?
* **Q5.** `s = 0.25` and `dt = 1e-6` in msprime's parameterisation (msprime's
  `s` is half of discoal's)?
* **Q6.** Were the 698 related individuals of the 3,202-sample panel kept?
  Relatives inflate haplotype homozygosity.
* **Q7.** "Sites present in both populations" for CEU/CHB: the intersection of
  the VCF records, or the sites segregating in the pooled sample? Table 5
  reports 4.8 M against Table 1's 6.2 M for chr1.
* **Q8.** Do the reported times include reading and parsing the input? The
  log separates the two.

### For us, before running

* **Q9.** Headline comparison: total time against total time (selscan
  re-parses its VCF every run, tidygensel does not) or scan against scan with
  the `gen_tibble` build reported separately? The scripts record both; the
  paper's framing is total time, which flatters tidygensel, so the fair
  presentation is probably both side by side with the build time stated.
* **Q10.** Peak memory for memory-mapped data: report `RssAnon` as the
  headline with maximum RSS beside it, or the reverse? The scripts record
  both.
* **Q11.** Should hapbin and rehh2 be included? rehh2 is the natural
  comparison for an R audience, and the paper's claim that it needs 275-734 GB
  is the most striking number in its Table 2. It would roughly double the
  work and needs the 512 GB node.
* **Q12.** Should selscan v2.0.3 be run for accuracy (the version whose rules
  tidygensel implements), so that the known v3 differences can be shown to be
  v3's rather than ours? It is cheap on the small datasets and prohibitive on
  the large ones; suggestion: accuracy on chr19 and the simulations only.
* **Q13.** The phased VCF importer: the benchmark needs it to stream 6.2 M
  sites × 3,202 samples into a backing file. Is its time to be reported as
  part of tidygensel's cost (it is a one-off that selscan pays on every run)?
* **Q14.** `--trunc-ok` is used throughout, following the paper. It changes
  which cores are scored (on the example data, 5,574 instead of 4,782 for
  iHS). Keep it, or run both?
* **Q15.** Repeats: 3 is thin for a shared machine. Is the minimum of 3 (what
  `08_tables.R` reports) the right summary, or should a variance be reported?
