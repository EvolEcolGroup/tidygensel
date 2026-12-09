# Benchmark plan: tidygensel and gensel against selscan, rehh and hapbin

A replication of the benchmark of the selscan 2.1 paper (Rahman, Smith &
Szpiech 2025, *Mol Biol Evol* 42(11): msaf275), with tidygensel and gensel
added to the tools compared there. Same datasets, same filters, same
parameters, same metrics, so that our numbers can be read next to their
Tables 2-6, S1 and Figure 3. The tools timed:

| tool | version | why |
|---|---|---|
| selscan | **v2.1.1** (git tag `v2.1.1`, built from source; the version named in the paper's Data Availability statement) | the version of the paper: our numbers for it calibrate our hardware against theirs |
| selscan | **v3.0.1** (release binary) | the latest release, what a user would run today; also the accuracy reference |
| tidygensel | the commit under test (installed, -O2) | |
| gensel | the commit under test (CMake Release, -O2), with its tidygensel submodule, or `GENSEL_CORE_DIR` pointing at the same C++ code tidygensel was installed from | the command-line front end of the same library: it reads the **same VCF files as selscan**, so its total times compare with selscan's directly, with no `gen_tibble` to build |
| rehh | 3.x from CRAN (3.2.3 at the time of writing) | the paper's "rehh2"; the natural comparison for an R audience |
| hapbin | v1.3.0 | the paper's other competitor |

**Two tiers (the one decision that is not the paper's).** rehh and hapbin are
one to several orders of magnitude slower than the other tools: in the paper
they needed up to 20 hours for a single run, and several of their cells did
not finish in 48 hours. Spending days of node time to establish that gap
again on whole chromosomes is not worth it, since a small dataset shows it in
minutes. So:

* **all six tools** run on the **small datasets** (`SMALL_DATASETS`:
  `chr19_small` and `xp_chr1_small`, 5 Mb windows of the real data with all
  the individuals, section 2.5). This is where rehh and hapbin are placed
  relative to the others, in `table_alltools`, `table_alltools_fold` (time
  relative to gensel) and `figure_alltools`;
* **the fast tools** (selscan v2.1, selscan v3.0.1, tidygensel, gensel) run
  the paper's full-size cells: whole chromosomes, the simulations and the
  scaling series, which is where the comparison that matters to the paper is
  made (Tables 2, 4, 5, 6 and S1).

`GRID_rehh=paper GRID_hapbin=paper` restores the paper's own cells for the
two slow tools, and `REHH_ALL_CELLS=1` adds the ones the paper reports as
unfinished. Each run of rehh or hapbin is stopped after 4 hours
(`TIME_LIMIT_rehh`, `TIME_LIMIT_hapbin`) instead of 48.

selscan v3.0.1 (and, optionally, v2.0.3, whose rules tidygensel implements)
is also the reference of the accuracy comparison (section 6), which further
checks that gensel's outputs are identical to tidygensel's, locus by locus.

Everything is in `paper/benchmark/` (excluded from the R package build by
`^paper$` in `.Rbuildignore`). Nothing has been run at scale: this directory
holds the design and the scripts, tested end to end on small data (section 9).

**Every tool can now be run on the real data.** The last missing piece was
reading a phased VCF into a phased `gen_tibble`, which tidypopgen does from
`dev` (0.4.4.9011 or later, PR #228): `lib/phased_vcf.R::read_phased_vcf()`
wraps `tidypopgen::gen_tibble(..., phased = TRUE)`. The import is a one-off
per dataset and is timed on its own row (`table_preparation`), because that
is the difference between the two front ends: gensel and selscan parse the
VCF on every run, tidygensel reads a `gen_tibble` that already exists.

---

## 1. What is measured

For each tool, dataset, statistic and number of threads, two times, two
memories and the number of loci scored:

| | selscan v2.1 / v3.0.1 | tidygensel | gensel | rehh | hapbin |
|---|---|---|---|---|---|
| **time, total** | `/usr/bin/time -v`, whole process | the same, whole `Rscript` | the same | the same, whole `Rscript` | the same |
| **time, scan only** | its log: `Program took` − `Input file loaded in` | the `loci_*()` call, without `gt_load()` | the sum of the per-chromosome scan times it prints | `scan_hh()` + `ihh2ihs()`/`ies2xpehh()`, without `data2haplohh()` | its own `Calculations took` |
| **one-off input preparation** (own row) | none: it parses the VCF on every run | building the `gen_tibble` (`stat = "build"`) | none: it parses the VCF on every run | none: it reads the VCF on every run | writing the hap files (`stat = "prepare"`) |
| **allocated memory** (headline) | peak `RssAnon` of the process tree (sampled) | the same | the same | the same | the same |
| **peak RSS** (beside it) | `/usr/bin/time -v` maximum resident set size | the same | the same | the same | the same |
| loci scored | lines of the `.out` | rows with `status == "ok"` | rows of the `.tsv` (it writes the scored loci) | rows with a score | lines of the output |

**Times (Q9, decided): both, for every tool.** The tools differ in kind:
selscan, gensel and rehh parse a text VCF on every run (over half the time,
for some of these datasets, by the paper's own account), while tidygensel
works on the file-backed matrix of a `gen_tibble` built once, and hapbin on
hap files written once. Every table therefore gives *total* and *scan only*
for every tool, and the one-off preparations (the `gen_tibble` build, the
hapbin hap files) on rows of their own (`table_preparation`), added to
neither. gensel is the fair end-to-end comparison with selscan — same input,
same work on every run — and tidygensel's scan time is the fair comparison of
the kernels; the pair measures what the `gen_tibble` buys when several
statistics are computed from one import.

**Memory (Q10, decided): allocated memory first, peak RSS beside it, with a
footnote.** tidygensel reads the genotypes through a memory map: the pages of
the backing file it touches count in its resident set, but they are page
cache, which the kernel can reclaim at any time, so its peak RSS overstates
what it needs by up to the size of the backing file (15 GB for chr6). The
memory sampler of `lib/common.sh` reads `/proc/<pid>/status` over the whole
process tree and records `RssAnon` (allocated, the headline) and `RssFile`
separately; `/usr/bin/time -v`'s maximum RSS goes beside it. The other tools
read their input into allocated memory, and the two numbers agree.

**The 48 hour cap**, as in the paper: every run is started under
`timeout 48h` (`TIME_LIMIT_S`); a run that hits it is recorded with status
`timeout` and shown as `*` in the tables, as the paper does; a run that fails
(for example killed for lack of memory, which is what rehh risks) is
recorded with its status and shown as `x`. rehh and hapbin run on the small
datasets only, where they should finish in minutes: their cap is 4 hours
(`TIME_LIMIT_rehh`, `TIME_LIMIT_hapbin`), so that a surprise costs an
afternoon, not two days.

**Repeats**: `REPS` per cell (default 3; 2 for both selscans and for gensel,
which like them parses the VCF on every run; 1 for rehh and hapbin). With three or more, the first is a
warm-up and is dropped; the tables give the minimum of the rest (the CSVs
also the median).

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
  unphased. All the tools need complete, phased data.
* `--rm-dup snps` removes duplicated positions. This is not in the paper but
  is needed for a like-for-like comparison: selscan v3 silently drops
  duplicated positions, tidygensel refuses them, and rehh refuses them unless
  told to drop them.
* `--set-id` gives every site the name `<chrom>_<pos>`, which is what the map
  file, the `gen_tibble` loci table and the comparison all key on. The source
  VCFs have `.` in the ID column for many sites.
* **MAF 0.05 is not applied here.** selscan, tidygensel and rehh apply it
  internally (`--maf`, `maf =`, `min_maf =`), as in the paper. hapbin cannot
  (it has no equivalent of selscan's `--skip-low-freq`) and gets a
  pre-filtered copy of its input (section 4). The number of sites that pass
  the filter is recorded for Table 1.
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
  reproducing the paper's command lines. With `--pmap` selscan uses
  position/10^6 as the genetic position, and so does tidygensel with
  `map = "physical"` (earlier versions used bp, giving integrals 10^6 larger;
  `07_compare_outputs.R` can rescale them with `MAP_SCALE=1e6`).

hapbin reads the same map file (same format as selscan's), with the genetic
column replaced by the position in Mb in physical mode. rehh has a single
position column and always integrates over the physical position from the
VCF, as in the paper; with `MAP_MODE=genetic` this is a mismatch (it changes
values, not run times), with `MAP_MODE=physical` it is not.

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

### 2.5 The small datasets (the all-tools comparison)

Two windows of the real data, cut by `02_filter.sh` from the filtered VCF of
their parent dataset (kind `region` in `datasets.tsv`), so that they pass
through exactly the same filters, individuals and genetic map:

| dataset | parent | window | what it is |
|---|---|---|---|
| `chr19_small` | `chr19` | chr19:10,000,001-15,000,000 | 5 Mb, all 3,202 individuals (6,404 haplotypes); 117,157 sites, 12,123 with MAF ≥ 0.05; iHS, nSL, iHH12, phased and unphased |
| `xp_chr1_small` | `xp_chr1` | chr1:10,000,001-60,000,000 | 50 Mb, CEU (99) against CHB (103); 294,251 sites; XP-EHH and XP-nSL |

Every tool runs every cell of these two (8 cells for rehh, 4 for hapbin, all
of them for the others), at every thread count.

The two windows are deliberately of different physical size, because what
costs time is haplotypes × sites, and the XP window has 404 haplotypes where
chr19 has 6,404. The sizes were **calibrated by measurement** (section 9), not
guessed: at 5 Mb the XP window ran gensel in 0.21 s, which is below the
resolution of the memory sampler, let alone a useful time; at 50 Mb the two
windows cost the tools about the same.

The windows are also where the cross-tool accuracy comparison (section 6.2)
has all six tools at once.

### 2.6 Summary of the datasets

`datasets.tsv` is the registry (name, kind, release/parent, chromosome or
window, samples, statistics, profile). `profile` marks which datasets the
4-core workstation can take (`ws`, section 7.4), which need a node (`full`,
which also includes the `ws` ones), and two tiny `test` datasets made by
`00_example_data.R` from selscan's own example data, on which
`make test-pipeline` runs every runner, the accuracy comparisons and the
tables in about 15 minutes (section 9). `paper_grid.tsv` lists the cells
(dataset, statistic, phasing, threads) that the paper reports, and which
tools it ran in each.


---

## 3. Statistics and parameters

All five statistics, phased and unphased (iHH12 is phased only): iHS, nSL,
iHH12, XP-EHH, XP-nSL, and the same with selscan's `--unphased` /
tidygensel's `phased = FALSE`, wherever a tool implements them (section 4).

selscan's defaults, which are also the paper's (its section S5): EHH cutoff
0.05, MAF 0.05, max extend 1 Mb, max extend nSL 100 loci, gap scale 20,000,
max gap 200,000. `config.sh` holds them once and every runner reads them from
there, so no tool can drift from the others; section 4 gives how each tool
receives them.

**`--trunc-ok` (Q14, decided): on in every timing run**, as in the paper's
command lines ("we set `--trunc-ok` to not discard markers at border"):
`--trunc-ok` for selscan, `trunc_ok = TRUE` for tidygensel,
`discard_integration_at_border = FALSE` for rehh (hapbin has no such
option). **The accuracy comparisons are run both with and without it**
(`ACC_TRUNC="1 0"`): the runs with it are the timing runs, those without are
made once, untimed, by `05_run_selscan.sh --accuracy` and
`06_run_tidygensel.R accuracy`.

Single-population statistics pool every individual of the dataset, as the
paper does deliberately ("we intentionally combine samples across populations
in order to evaluate a large-sample scenario"). Cross-population statistics
use CEU (99) against CHB (103) on chromosome 1.

Threads: `THREADS="1 4 16"` on a node, `"1 4"` on the workstation. The paper
reports 1 and 16; which cells run at which thread count is in section 7.3.

---

## 4. Tools, versions, and how each gets the same data and parameters

### 4.1 What each tool implements

| | iHS | iHS unphased | nSL | nSL unphased | iHH12 | XP-EHH | XP-EHH unphased | XP-nSL | XP-nSL unphased |
|---|---|---|---|---|---|---|---|---|---|
| selscan v2.1, v3.0.1 | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| tidygensel | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| gensel | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| rehh 3.x | ✓ | ✓ (¹) | – | – | – | ✓ | ✓ (¹) | – | – |
| hapbin 1.3.0 | ✓ | – | – | – | – | ✓ | – | – | – |

(¹) rehh's `scan_hh(phased = FALSE)` computes EHH among the individuals
homozygous for the core allele, not selscan 2.0's multilocus-genotype
statistic: the same name for a different statistic. It is timed (the paper's
Table 4 does) but its values are not expected to agree.

`lib/common.sh` (`tool_supports`) encodes this table; a tool never runs a
cell it does not implement.

### 4.2 Obtaining the tools

| tool | how | tested here |
|---|---|---|
| selscan v3.0.1 | release binary, `01_download.sh selscan` | yes (the accuracy runs on the example data) |
| selscan v2.1 | `01b_build_tools.sh selscan21`: source tarball of the git tag (`SELSCAN21_TAG`, default `v2.1.1`), `make -f Makefile_linux selscan` (-O3, its own flags), smoke test on its `example/` data | **yes**: builds in about 1 minute (`nice -n 19`, `-j1`) and scores 4,781 loci of `example.hap` (v3.0.1: 4,782) |
| selscan v2.0.3 | the same, `01b_build_tools.sh selscan203` (`Makefile.lin`), only if `RUN_SELSCAN203=1` | no |
| hapbin v1.3.0 | bioconda (`environment.yml`); otherwise `01b_build_tools.sh hapbin` builds the source tarball of the tag with CMake (OpenMP, MPI off, its default `-march=native`) | **yes**: builds in 17 s, `ihsbin` and `xpehhbin` run on selscan's example data |
| rehh | CRAN, `install.packages("rehh")` (3.2.3); `01b_build_tools.sh rehh` checks it, and installs it with `INSTALL_REHH=1` | **yes**: 3.2.3 installed in a scratch library, every rehh run of the test pipeline |
| tidygensel | `R CMD INSTALL --library=$TG_LIB`; the runner refuses a `pkgload::load_all()` build (-O0, 2-3x slower) | yes |
| gensel | `01b_build_tools.sh gensel`: a clone of `GENSEL_REPO` at `GENSEL_REF` with its tidygensel submodule (or the checkout `GENSEL_SRC`), CMake `Release` (-O2, its defaults, including the JCC erratum mitigation on x86-64); smoke test on the example VCF of its own tests | **yes**: builds in 8 s and scores 164 loci of its example VCF |

### 4.3 selscan v2.1 and v3.0.1

**December 2026: only selscan v3.1.0 is run.** v3.1.0 (13 November 2026)
fixed most of the differences between selscan and tidygensel, and
tidygensel now follows its rules (`dev_notes/decisions.md` section 2), so
it is both the timing comparison and the accuracy reference. The tool id
`selscan3` now means v3.1.0 (`SELSCAN3_VERSION`, downloaded and unpacked
by `01_download.sh selscan`); `selscan21` is no longer in the default
`TOOLS`, and the IMPUTE-input accuracy runs (`selscan3_thap`) are off
(`ACC_THAP=0`), since v3.1.0 gives the same results from VCF input.
Expected accuracy (`07_compare_outputs.R`, checked on selscan's example
data): identical values and loci for every statistic, except that v3.1.0
also scores the unphased iHS and nSL cores with fewer than two homozygous
individuals of a class, where EHH is undefined. The text below describes
the earlier set-up.

Identical command lines (`05_run_selscan.sh`): `--vcf` (and `--vcf-ref`),
`--map` for iHS/iHH12/XP-EHH (or `--pmap`), `--cutoff 0.05 --maf 0.05
--max-extend 1000000 --max-extend-nsl 100 --gap-scale 20000 --max-gap 200000
--trunc-ok --threads N`, `--unphased` where relevant. **Version note:** the
paper's Data Availability statement says v2.1.1 was used, not v2.1. v2.1.1's
release notes list fixes that matter here: MAF cut-off edge cases ("improving
agreement with v2.0"), low minor allele counts (zero and infinite iHS/nSL),
the nSL distance cutoff in multi-parameter mode, and "XPEHH now uses genetic
distance from map files instead of defaulting to physical distance", i.e. in
v2.1 XP-EHH ignores `--map`. We therefore build the tag `v2.1.1` by default
(the paper's version); `SELSCAN21_TAG=v2.1` builds the original v2.1 release
(Q16, resolved).

### 4.3b gensel (`05d_run_gensel.sh`)

gensel takes the same parameters as selscan and tidygensel, from `config.sh`:
`--maf` (single-population statistics), `--cutoff` (all but nSL),
`--max-extend` (`P_MAX_EXTEND` bp; `P_MAX_EXTEND_NSL` loci for nSL and
XP-nSL), `--gap-scale`, `--max-gap`, `--trunc-ok`, `--threads`, and
`--unphased` for the unphased cells (the VCFs are phased, so the unphased
statistics have to be asked for). Its input is exactly selscan's: the same
filtered VCF, or the same two per-population VCFs (`--vcf`, `--vcf-ref`).

Two differences from selscan's command line, neither of which changes a
result:

* **the map.** gensel matches the map to the VCF by chromosome *name* and
  position (selscan reads the map row by row and ignores its first column),
  while `03_genetic_map.R` writes the bare chromosome name (`19`) for
  selscan. The runner therefore writes `<dataset>.gensel.map` once per
  dataset: the same genetic positions, with the VCF's chromosome names. With
  `MAP_MODE=physical` it passes `--pmap`, as selscan does.
* **the output.** gensel writes a TSV with a header and tidygensel's columns
  (10 significant digits), only for the scored loci, plus a `.log`. The scan
  time of each chromosome is in its progress output, which is what the tables
  report as the scan alone; its log's total minus that is recorded as the
  load.

Since gensel and tidygensel compile the same C++ code, their outputs must
agree exactly; section 6.3 checks it on every cell.

### 4.4 rehh (`05c_run_rehh.R`)

Each run does what a rehh user does, as in the paper (section S5):
`data2haplohh()` reads the VCF (timed as the load), `scan_hh()` integrates,
`ihh2ihs()` / `ies2xpehh()` make the score.

| selscan | rehh | match |
|---|---|---|
| `--cutoff 0.05` | `limehh = limehhs = 0.05` | same |
| `--maf 0.05` with `--skip-low-freq` | `data2haplohh(min_maf = 0.05)`, `ihh2ihs(min_maf = 0.05)` | rehh drops MAF ≤ 0.05, selscan MAF < 0.05: sites at exactly 0.05 differ |
| `--gap-scale 20000` | `scalegap = 20000` | same (capping a gap at the scale = scaling its distance by scale/gap) |
| `--max-gap 200000` | `maxgap = 200000` | same |
| `--trunc-ok` | `discard_integration_at_border = FALSE` | same |
| `--max-extend 1000000` | — | **none in `scan_hh()`**: rehh extends until EHH decays, a gap or the chromosome end (makes it slower, changes a few values) |
| EHH integrated down to 0 | `lower_ehh_y_bound = lower_ehhs_y_bound = 0` | same (rehh's default integrates only above the cutoff) |
| trapezoids between markers | `interpolate = TRUE` (default) | same |
| allele 1 = derived | `polarize_vcf = FALSE`: REF = ancestral, ALT = derived | same |
| genetic map (`--map`) | — | rehh has one position column: physical (bp) always; matches `MAP_MODE=physical` only |
| binomial homozygosity | its default (H2, "binomial") | same |
| per allele cutoff, stop when both decayed | rehh stops each allele at its cutoff | same in principle; rehh's vignette lists small hard-wired differences |
| XP-EHH from pooled-EHH cutoff | `ies2xpehh()` of two `scan_hh()` (iES, Sabeti's EHHS) | close: each population is integrated on its own |

`data2haplohh(vcf_reader = ...)`: the paper used `"vcfR"`, which reads the
whole VCF into a character matrix (the paper's 275-734 GB); we default to
`"data.table"`, rehh's own default and the fairer choice to rehh, and keep
`REHH_VCF_READER=vcfR` to reproduce the paper (open question Q17). Either way
rehh reads the full filtered VCF and filters by MAF itself, as in the paper.

### 4.5 hapbin (`05b_run_hapbin.sh`)

| selscan | hapbin | match |
|---|---|---|
| `--cutoff 0.05` | `--cutoff 0.05` | same |
| `--maf 0.05` on the cores | `--minmaf 0.05` (iHS), `--minmaf 0` (XP-EHH, as selscan: no MAF filter) | same |
| `--skip-low-freq` (haplotypes from MAF ≥ 0.05 sites only) | **no equivalent**: hapbin uses every site of its input | we give hapbin a MAF-pre-filtered input for iHS, so that its haplotypes are selscan's (the paper did this only for its neutral simulation; `HAPBIN_PREFILTER=0` reproduces the paper) |
| `--gap-scale 20000` | `--scale 20000` | same |
| `--max-gap 200000` | — | **none**: gaps are only scaled |
| `--max-extend 1000000` | `--max-extend 1000000` | same (bp) |
| binomial homozygosity | `--binom` | same (as in the paper) |
| `--trunc-ok` | — | **none**: cores whose extension reaches the chromosome end are always dropped, and the two loci at each end are never cores; hapbin's outputs are tagged "tr0" and compared accordingly |
| threads | `OMP_NUM_THREADS` | as in the paper |
| map | the same selscan map file, restricted to the sites of the hap file (genetic column = position in Mb in physical mode) | same |

Input: `bcftools convert --haplegendsample` (as in the paper) gives the
IMPUTE hap files, uncompressed (hapbin does not read gzip), once per dataset
and timed as a preparation step; `HAPBIN_FORMAT=hapbin` converts them once
more to hapbin's binary format (1 bit per allele instead of 2 bytes). hapbin
v1.3.0's outputs differ from its current source: `ihsbin` writes `Location
iHH_0 iHH_1 iHS "Std iHS"` with iHS = ln(iHH_0/iHH_1), `xpehhbin` writes
`Location iHH_A1 iHH_B1 iHH_P1 XPEHH` (natural log, no standardised column);
`07_compare_outputs.R` reads both forms. `xpehhbin` declares `-e` for both
`--hapB` and `--max-extend`; with the long option names it parses correctly
(checked: `--max-extend 1000` changes the output).

---

## 5. Pipeline

| script | what it does |
|---|---|
| `00_example_data.R` | the two tiny `test` datasets from selscan's example data (no downloads, no bcftools) |
| `01_download.sh` | VCFs, sample panels, genetic maps, the selscan v3.0.1 binary (resumable; `DRY_RUN=1` prints the URLs) |
| `01b_build_tools.sh` | selscan v2.1 (and v2.0.3) from source, hapbin (PATH or source), rehh check; smoke tests each |
| `02_filter.sh` | the filters of section 2.2; `<name>.vcf.gz`, `.sites.tsv`, `.samples`, Table 1 counts |
| `03_genetic_map.R` | interpolates the genetic map onto the sites, writes the selscan `.map` |
| `04_simulate.py` | the msprime datasets, filtered the same way, with their map |
| `05_run_selscan.sh` | selscan v2.1 and v3.0.1, timed (`--accuracy`: the untimed runs without `--trunc-ok`, and v2.0.3) |
| `05b_run_hapbin.sh` | hapbin, timed (input preparation timed once per dataset) |
| `05c_run_rehh.R` | rehh, timed (`self-test` on the example VCFs) |
| `05d_run_gensel.sh` | gensel, timed, on selscan's input (writes the map with the VCF's chromosome names once per dataset) |
| `06_run_tidygensel.R` | `build` (one `gen_tibble` per dataset, timed on its own), `scan` (timed), `accuracy` (untimed, without `trunc_ok`), `self-test` |
| `07_compare_outputs.R` | accuracy, section 6 |
| `08_tables.R` | the tables and figures, section 8 |
| `10_workflows.sh` | whole workflows from the VCF, timed for selscan, gensel and tidygensel (section 5.1) |
| `10b_workflow_tidygensel.R` | the tidygensel steps of 10 (import, grouped scans, XP pairs) |
| `10c_workflow_tables.R` | the workflow table: preparation, analysis, total and scans per tool |
| `Makefile` | `make PROFILE=ws all`, `make PROFILE=full all`, `make test-pipeline`, `make slurm`, `make check`, `make datasets` (lists the cells each tool will run) |
| `config.sh`, `datasets.tsv`, `paper_grid.tsv` | the configuration, the datasets, the paper's cells |
| `lib/common.sh` | registry, grids, tool support, `run_timed` (`/usr/bin/time -v`, memory sampler, 48 h cap), log parsers |
| `lib/bench.R` | the same for the R drivers (06, 05c) |
| `lib/scan_call.R` | loading the installed tidygensel, and the call of each statistic (06, 10b) |
| `lib/phased_vcf.R` | **the stub**, the `gen_tibble` builder around it, and the haplotype-matrix path used by the test data |
| `slurm/job.sbatch.tmpl` | one job per (tool, dataset, statistic), written by `make slurm` |
| `environment.yml` | conda environment (R deliberately not included) |

Every run, whatever the tool, appends one row to `$RES_DIR/timings.tsv`
(role, tool, version, dataset, statistic, phasing, threads, repeat, map,
trunc_ok, status, wall, allocated, peak RSS, file-backed, CPU %, load, scan,
loci scored, output) and writes its output to
`$RES_DIR/out/<tool>/<dataset>.<stat>.<phasing>.tr<0|1>.t<threads>.*`. Every
script is restartable: finished work is detected and skipped.

### 5.1 Workflows (10_workflows.sh, December 2026)

The cells above time one statistic on one sample at a time. On whole
chromosomes with 16 threads, reading the VCF then takes as long as the scans
of tidygensel and gensel, so their whole runs mostly measure the readers.
Users rarely stop at one scan: they scan each population of a panel, or
every pair of groups. Two such workflows are timed from the filtered VCF of
one whole chromosome (`WF_DATASET`, default chr19: NYGC, 3,202 individuals),
phased, at the largest of `THREADS`:

- **pop:** iHS and nSL in each of the 26 populations of the 1000 Genomes
  samples (74 to 179 individuals each);
- **xp:** XP-EHH between every pair of the continental groups AFR, AMR, EAS,
  EUR and SAS (490 to 893 individuals each; 10 pairs).

Each tool runs the workflow as a user would: selscan reads one population per
VCF, so `bcftools +split` writes them in one pass (timed as its preparation),
and each run is followed by `selscan norm`; gensel reads the whole VCF with a
sample file (`--pops`: all populations in one run, one run per pair);
tidygensel imports the VCF into a `gen_tibble` once (timed), then runs one R
process per statistic grouped by population, or one for all the pairs. The
whole workflow, preparation included, is repeated `WF_REPS` times (default
2), alternating the order of the tools. `10c_workflow_tables.R` reports for
each tool the preparation, the analysis, their total and the scans alone,
the speed-ups over selscan, and the scored loci over all groups (the three
tools must agree). Results: `$RES_DIR/workflows/`.

---

## 6. Accuracy

`07_compare_outputs.R` makes three comparisons.

**6.1 tidygensel against selscan v3.0.1** (and v2.0.3 if run), for every
(dataset, statistic, phasing), **with and without `--trunc-ok`**. selscan
v3.0.1 is run on two inputs: the VCF of the timing runs, and the IMPUTE hap
files of `lib/impute.sh` through `--thap` (phased statistics). The reason is
a finding of the test pipeline (section 9): selscan v3.0.1's VCF reader gives
different phased XP results from its `.hap`/`--thap` readers on the same
data, and the latter are the ones that agree with selscan v2.0 and with
tidygensel; the IMPUTE-input runs are therefore the reference, and the VCF
runs are compared too. The script aligns the outputs by locus name and
reports the loci scored by each, the fraction of common loci whose values are
**identical to the six digits selscan prints** (both integrals and the
score), and Pearson and Spearman correlations. What counts as success is
fixed in advance from `dev_notes/decisions.md` section 2, which makes this a
test rather than a description:

| statistic | expectation against v3.0.1 | why |
|---|---|---|
| iHS phased | **identical**, same loci | v2 and v3 agree |
| iHH12 phased | **identical**, same loci | |
| XP-EHH, XP-nSL phased | **identical**, same loci | |
| nSL phased | **same loci**, values differ | v3 stops integrating phased nSL at `--cutoff` although nSL has no cutoff; tidygensel follows v2 and the published definition |
| all unphased | correlation only | v3 differs from v2.0.3 in documented ways |
| any, without `--trunc-ok` | as above, plus a few extra cores in tidygensel at the chromosome ends | v3 checks the chromosome edge before the cutoff, so it drops a core whose EHH decays exactly at the last locus |
| XP-EHH, XP-nSL phased, **VCF input** | correlation (reported, not a failure) | selscan v3.0.1's VCF reader (finding 1 of section 9) |

Against v2.0.3 (Q12: optional, `RUN_SELSCAN203=1`): values identical on the
common loci except exact ties between EHH and the cutoff in iHS (about 1 %);
the sets of loci differ in documented ways. v2.0 is 20-50x slower than v2.1
(it did not finish within 48 hours on most of the paper's datasets at one
thread), so it is worth running on chr19 and xp_chr1 only.

**6.2 All the tools against each other**, for iHS and XP-EHH (what rehh and
hapbin implement; on the small datasets, where all of them run), as the
paper's Table 7 (Pearson correlation of
unstandardised iHS on chr19: 0.965-1.000 between its tools) and its section
3.7 (standardised scores, "over 0.96" for hapbin and rehh2). Each tool's
score is first put on a common scale (log10 of ALT over REF for iHS, of
population a over b for XP-EHH; rehh and hapbin use natural logs and REF over
ALT), and three Pearson (and Spearman) correlations are reported per pair of
tools on their common loci:

* the unstandardised scores (the paper's Table 7);
* the scores all standardised by one procedure (100 bins of ALT frequency for
  iHS, as selscan's `norm` and tidygensel; genome-wide for XP-EHH, where a
  linear transformation changes no correlation), which isolates the
  integrals from the tools' different binnings;
* each tool's own standardised score, where it has one (tidygensel, rehh,
  hapbin's iHS), which is what users see.

These are expected to be high but not 1 for rehh and hapbin (no max extend
in rehh, no trunc-ok or max gap in hapbin, rehh's small hard-wired
differences, physical distances in rehh) and 1 for selscan v3.0.1 against
tidygensel where 6.1 says identical, and for gensel against tidygensel.

**6.3 gensel against tidygensel** (`accuracy_gensel.tsv`,
`table7_gensel`), for every output gensel produced. The two programs compile
the same kernel and the same results layer and differ only in how they read
the data, so the expectation is **identity**: the same scored loci, and every
value column (frequencies, integrals, unstandardised and standardised scores)
equal to within a relative difference of 1e-8 — the tolerance of gensel's own
end-to-end tests, set by the 10 significant digits it prints. Anything else
is a FAILURE. With 6.1, this extends the agreement with selscan to gensel,
and it is also a check on the benchmark itself: the two front ends are given
the same data and parameters through entirely different code paths (a VCF and
`--map` against a `gen_tibble` and a `genetic_dist` column), so a
disagreement is as likely to be a mistake in a runner as in the library.

---

## 7. Hardware, disk, memory, time

### 7.1 Disk

| | size |
|---|---|
| downloads (4 chromosomes + maps + panels) | 4.1 GB |
| tool sources and binaries | 0.2 GB |
| filtered VCFs, bgzipped | ~3 GB |
| simulations (`sim_neutral` dominates; raw deleted after filtering) | ~15 GB, ~16 GB transient peak |
| `gen_tibble` backing files, 1 byte per genotype: chr19 4.8, chr10 9.5, chr6 15.4, chr1 15.5, xp_chr1 1.0, sim_sweep 2.2, sim_neutral 19.5, scaling 4 | **72 GB** |
| hapbin hap files, now only for the two small datasets (2 bytes per allele) | ~1 GB (the paper-grid variant needs ~60 GB, or ~4 GB with `HAPBIN_FORMAT=hapbin`) |
| the two small datasets (filtered VCFs, maps, `gen_tibble`s, hap files) | ~1.5 GB |
| outputs (selscan x 2, gensel, rehh, hapbin, tidygensel: one full result per cell) | ~18 GB |
| optional uncompressed VCFs (`DECOMPRESS_VCF=1`) | +180 GB |

**Plan for 150 GB** for the full set (add 180 GB for uncompressed VCFs, and
~60 GB if hapbin is run on whole chromosomes with `GRID_hapbin=paper`).

### 7.2 Memory

selscan (v2.1 and v3.0.1) peaked at 3.7 GB in the paper, hapbin at 4.4 GB on
the real data and 24-28 GB on the sweep simulation, and tidygensel's state is
O(number of haplotypes) per sweep, plus about 20 bytes per locus of the
chromosome for its cumulative distances (shared by the chunks of a sweep)
and event accumulators that grow to the largest offset used (usually close
to where EHH decays), plus the output tibble (about 500 MB for chr1). **rehh is the exception**: it reads the whole VCF into R before
filtering (the paper: 275 GB for chr19, 734 GB for chr1, with the vcfR
reader). With the data.table reader we expect about 8 bytes per genotype for
the character matrix, ~125 GB for chr1 or chr6, plus the haplotypes; its jobs
ask for most of a 512 GB node, and a run that exceeds it is recorded as
`killed`. rehh is therefore not in the workstation profile.

### 7.3 Time, and which cells each tool runs

Running every tool on every cell is out of the question: the full factorial
(7 datasets × all statistics × 2 phasings × 3 thread counts × 3 repeats) is
about **25 node-days per selscan version** on the paper's numbers (dominated
by `sim_neutral` and the single-threaded runs), so **50 node-days for the two
selscans**, before rehh and hapbin — and rehh and hapbin on whole chromosomes
would cost more than everything else together, to show a gap that the small
datasets show in minutes (the two tiers, above). The grids are therefore
(`GRID_<tool>`, `paper_grid.tsv`):

| tool | cells | repeats | estimated cost (from the paper's run times) |
|---|---|---|---|
| tidygensel | **full**: every cell, at 1, 4 and 16 threads | 3 | ≤ 1 node-day (predicted: minutes per run; measuring it is the point) |
| gensel | **full**: the same cells | 2 | ≤ 1 node-day, plus parsing each VCF on every run (which is the point of timing it beside selscan) |
| selscan v3.0.1 | **paper+max+small**: every cell of the paper at 1 and 16 threads (beside v2.1), every other cell at 16 threads (beside tidygensel and gensel), and the small datasets | 2 | ~4 node-days |
| selscan v2.1 | **paper+small**: Tables 2, 4, 5, 6 and S1, at 1 and 16 threads, and the small datasets | 2 | ~3 node-days |
| hapbin | **small**: every cell it implements of the two small datasets, at every thread count | 1 | hours (4 h cap per run) |
| rehh | **small**: the same | 1 | hours (4 h cap per run); run one pilot cell first (section 2.5) |
| accuracy runs, once, at 16 threads: selscan v3.0.1 VCF without `--trunc-ok`; selscan v3.0.1 IMPUTE input with and without it (phased); tidygensel without it | every cell | 1 | ~2 node-days |
| selscan v2.0.3 (optional) | chr19, xp_chr1 | 1 | ~1-2 node-days |

**About 11 node-days of CPU in all** (the earlier estimate was 16, with rehh
and hapbin on whole chromosomes). With one exclusive-node job per (tool,
dataset, statistic) (`make slurm`), the wall clock is the longest job: about
a day with ten nodes in parallel (the longest are selscan's single-threaded
`sim_neutral` runs, about 13 h each). On a single node it is about ten days.

If that is still too much, in order of savings: drop the 4-thread point
(`THREADS="1 16"`), drop `sim_neutral` at one thread for everything but
phased iHS (it is ~40 % of the selscan cost), and drop the second repeat for
the runs longer than an hour.

### 7.4 What runs on a 4-core, 15 GB workstation

`PROFILE=ws` selects `chr19`, `xp_chr1`, the two small datasets, `sim_sweep`,
`scale_10k` and `scale_50k` (about 12 GB of disk plus ~4 GB of hap files).
With `THREADS="1 4"`: selscan v2.1 ~12 h, selscan v3.0.1 ~28 h, tidygensel
and gensel under an hour each, and rehh and hapbin only on the small
datasets, a few hours between them: **about two days** in sequence. An
overnight run: `STATS=ihs THREADS=4 TOOLS="selscan21 selscan3 tidygensel
gensel"`. The all-tools comparison on its own is an hour or two:
`DATASETS="chr19_small xp_chr1_small" THREADS="1 4" make selscan gensel
tidygensel hapbin rehh compare tables`. Use `nice` (the default) if the
machine is shared. rehh now fits the workstation, since it reads only a 5 Mb
window.

chr10, chr6, chr1 and `sim_neutral` are excluded for **time and disk**, not
memory: a workstation could run them given a few weeks and 200 GB.

---

## 8. Outputs

`08_tables.R` writes Markdown (with the footnotes) and CSV into
`$RES_DIR/tables`, mirroring the paper, with the tools side by side and, for
each, four columns: **time total, time scan, allocated GB, peak RSS GB**.
Tables 2, 4, 5, S1 and 6 hold the full-size datasets and the four fast tools;
the small datasets, where rehh and hapbin also run, have tables of their own:

| ours | the paper's |
|---|---|
| `table1_datasets` | Table 1: individuals, haplotypes, sites, sites with MAF ≥ 0.05 |
| `table_alltools` | (not in the paper) every tool on the small datasets |
| `table_alltools_fold` | (not in the paper) the same, as total time relative to gensel's |
| `table2_ihs` | Table 2: phased iHS per dataset and thread count |
| `table4_phasing` | Table 4: phased against unphased iHS |
| `table5_xp` | Table 5: XP-EHH (and XP-nSL) |
| `tableS1_other` | Table S1: nSL, iHH12 |
| `table6_scaling` | Table 6: 10K-500K haplotypes |
| `table_preparation` | (not in the paper) the one-off preparations: tidygensel's `gen_tibble` build, hapbin's hap files |
| `table_all_runs` | every cell of every tool, with its status |
| `table7_accuracy` | tidygensel against selscan v3.0.1 (and v2.0.3), with and without `--trunc-ok` |
| `table7_gensel` | (not in the paper) gensel against tidygensel: expected identical |
| `table7_crosstool` | Table 7: correlation matrix between the tools (lower triangle), unstandardised, standardised by one procedure, and natively standardised |
| `figure3_scaling.png` | Figure 3: time and allocated memory against the number of haplotypes |
| `figure5_tradeoff.png` | Figure 5: time against allocated memory on one chromosome |
| `figure_alltools.png` | (not in the paper) total time of every tool on the small datasets, by statistic and thread count (log scale) |

Cells stopped at the cap (48 hours, as in the paper; 4 hours for rehh and
hapbin) are `*`, failed runs `x`, cells not run or not implemented `-`. In
`table_alltools_fold` a stopped run is shown as `> n`, n being the cap over
gensel's time in that cell. Every timing table carries the two footnotes
(what *total* and *scan* mean for each tool; why allocated memory leads and
what peak RSS includes for a memory-mapped backing file).
`runs_summary.csv` keeps the per-cell minimum, median and repeat count.

A figure the paper does not have, worth adding: scan time against the number
of haplotypes *at a fixed number of loci* and against the number of loci *at
a fixed number of haplotypes*, which is where a PBWT sweep should separate
most visibly from extending each core (the scaling datasets give the first
axis).

---

## 9. What has been tested, and what it found

### 9.1 The pilot on real data (5 November 2026)

The small datasets were built and every tool was run on them, on a 24-core
Intel i9-13900 with 125 GB, GCC 13.3.0, R 4.5.2, bcftools 1.23.1, everything
under `nice -n 19` (so these are wall clocks on a shared desktop, not the
numbers the paper will report). This is what the two tiers cost, at 4 threads,
one cell per dataset:

| tool | chr19_small total / scan | allocated | xp_chr1_small total / scan | allocated |
|---|---|---|---|---|
| gensel | 3.5 s / 0.15 s | 0.05 GB | 1.3 s / 0.43 s | 0.14 GB |
| hapbin | 24.6 s / 24.3 s | 0.04 GB | 8.7 s / 8.0 s | 0.11 GB |
| selscan v3.0.1 | 43.0 s / 39.9 s | 0.03 GB | 43.2 s / 42.3 s | 0.21 GB |
| selscan v2.1.1 | 48.4 s / 39.6 s | 0.03 GB | 46.5 s / 43.7 s | 0.21 GB |
| rehh | 350 s / 68 s | **21.7 GB** | 185 s / 125 s | 2.4 GB |

rehh's whole tier (8 cells, 1 and 4 threads, phased and unphased) took about
45 minutes, its slowest cell being chr19_small iHS at 1 thread (628 s). Nothing
came near the 4 h cap, and the gap the tier exists to show is there: a hundred
fold in total time between gensel and rehh, and rehh needing 22 GB where the
others need tens of megabytes. **Q26 is settled** — chr19 stays at 5 Mb; chr1
moved from 5 Mb to 50 Mb, because 202 individuals at 5 Mb ran gensel in 0.21 s,
too short to measure (one repeat's peak memory fell between two samples of the
0.2 s sampler). **Q27 is settled**: hapbin keeps the MAF-pre-filtered input.
Given the full window instead, as the paper does, it takes 143 s instead of
24.6 s and a 1.5 GB hap file instead of 155 MB, for 24 more loci — and it is
then doing strictly more haplotype work than selscan and gensel, which build
haplotypes from the MAF ≥ 0.05 sites only (`--skip-low-freq`).

The agreement on real data (`accuracy_crosstool.tsv`, Pearson on the
unstandardised scores) is what section 6 predicts:

| pair | chr19_small iHS | xp_chr1_small XP-EHH |
|---|---|---|
| gensel vs selscan v2.1.1 | 0.999999999999 | 0.999999999999 |
| hapbin vs gensel | 0.999999997 (102 fewer loci) | 0.99988 (210 fewer) |
| selscan v3.0.1 vs v2.1.1 | 1.000000 | 0.99997 (32 fewer loci) |
| rehh vs gensel | 0.955 | — |

rehh's 0.955 is the genetic/physical map mismatch of section 4.4, not a
disagreement about the statistic. selscan v3.0.1's missing XP loci are
finding 1 below.

**Four bugs the pilot found**, none of which the dry runs or the example data
could have shown:

1. **Every cross-population dataset filtered to nothing.** `filter_vcf` passed
   `-S` and `-g ^miss` to one `bcftools view`, and bcftools applies the
   filters *before* it subsets the samples ("filtering comes (usually) first",
   `bcftools view --help`), so `-g ^miss` tested the individuals about to be
   dropped and rejected every site. It is invisible on `chr19`, whose sample
   "subset" is the whole file, and empties CEU and CHB completely. The filters
   now run in a second `bcftools view`; checked to be byte-identical on chr19,
   where the subset is a no-op.
2. **The region cut matched no chromosome.** `datasets.tsv` names chromosomes
   as the file names of the release do (`chr1`), but the phase 3 GRCh38 VCFs
   call that chromosome `1`. `cut_region` now resolves the name against the
   source VCF's index.
3. **Nothing noticed an empty VCF.** `summarise()` now stops on zero sites,
   instead of leaving it to show up much later as a tool scoring no loci.
4. **Two genetic maps per chromosome.** `plink.GRCh38.map.zip` holds both
   `plink.chr19.GRCh38.map` (which says `19` in column 1) and
   `plink.chrchr19.GRCh38.map` (which says `chr19`); the anchors are the same.
   `find_map_file` matched both and stopped as ambiguous.

One more thing the R drivers needed: `config.local.sh` can put bcftools and
bgzip on the `PATH`, but only the shell runners were seeing it, so
`lib/dump_config.sh` now passes `PATH` through and `read_config()` applies it.

Still blocked, as expected: **tidygensel cannot be timed on the real VCFs**
until tidypopgen can import a phased VCF (Q13). gensel is not affected — it
reads the VCF itself — so everything above has gensel standing in for the
shared kernel.

### 9.2 Before any data was downloaded

* `make check` (`bash -n`, `py_compile`, R `parse()` on every script) and
  `make datasets` (the cells each tool will run: on the full profile with
  `THREADS="1 4 16"`, tidygensel 153, gensel 153, selscan v3.0.1 78, selscan
  v2.1 51, rehh 12 and hapbin 6, the last two on the small datasets only).
* `03_genetic_map.R` on a synthetic anchor map in both layouts (Beagle PLINK,
  SHAPEIT b38): interpolation, extrapolation at both ends, monotonicity.
* `lib/common.sh`: the memory sampler (211 MB for a process tree whose
  `/usr/bin/time -v` peak RSS was 206 MB, with the allocated/file split); the
  48 h cap (`timeout`); **a bug fixed**: the wall clock parser kept only the
  seconds field of times over a minute (the label of that line contains
  colons); now checked on `0:07.34`, `12:34.56` and `1:02:03`.
* **Building the tools here** (`nice -n 19`, one job): selscan v2.1 from the
  tag's source in about a minute (smoke test: 4,781 loci of `example.hap`);
  hapbin v1.3.0 from the tag's source in 17 s (smoke test: 5,310 loci;
  `xpehhbin --max-extend` checked to take effect despite its clash with
  `-e`); rehh 3.2.3 from CRAN into a scratch library; **gensel** from a
  checkout with `GENSEL_CORE_DIR` pointing at tidygensel's `src` in 8 s
  (smoke test: 164 loci of its example VCF).
* `DRY_RUN=1` through every runner on chr19 and xp_chr1 of the full profile:
  the command lines of the five tools were checked by hand (inputs, maps,
  `--trunc-ok`, `--thap`, the 48 h `timeout`, `OMP_NUM_THREADS`, rehh's
  arguments).
* **gensel against tidygensel on selscan's example data** (`05d_run_gensel.sh`
  and `06_run_tidygensel.R` on the two `test` datasets, 1 and 2 threads, then
  `07_compare_outputs.R`): 18 gensel runs, all `ok`, and **every one
  identical to tidygensel's output** — the same scored loci (5,574 phased
  iHS, 2,214 unphased, 12,885 XP) and every value column equal to a relative
  difference below 5e-10 (the limit of the 10 digits gensel prints), for
  iHS, nSL, iHH12, XP-EHH and XP-nSL, phased and unphased. Cross-tool
  correlations between the two are 1. This exercised the whole gensel path:
  the map rewritten with the VCF's chromosome names, the parameters of each
  statistic, `--unphased`, the log parser (scan time per chromosome) and
  `table7_gensel`.
* **The whole pipeline on the `test` profile** (`make test-pipeline`: every
  runner on selscan's example data, with the five tools, timing and accuracy
  runs, comparison and tables; 1 and 2 threads, 2 repeats):
  136 runs, all `ok` (selscan v2.1: 36; selscan v3.0.1: 27 on VCF and 10 on
  IMPUTE input; tidygensel: 47, including the two `gen_tibble` builds; rehh:
  8; hapbin: 8, plus its input preparation), all tables written. The
  accuracy comparison met every expectation of section 6:

  | tidygensel vs selscan v3.0.1 (IMPUTE input) | loci with / without `--trunc-ok` | identical to 6 digits | Pearson r |
  |---|---|---|---|
  | iHS phased | 5,574 / 4,782, same sets | 100 % | 1.00000 |
  | iHH12 phased | 5,574 / 5,477, same sets | 100 % | 1.00000 |
  | XP-EHH phased | 12,885 / 12,737, same sets | 100 % | 1.00000 |
  | XP-nSL phased | 12,885 / 12,737, same sets | 100 % | 1.00000 |
  | nSL phased | 5,574 / 5,374, same sets | 7.8 % | 0.9974 (v3's cutoff) |
  | unphased (VCF input) | | 24-60 % | 0.88-0.999 (known) |

  and, between all the tools (`table7_crosstool`, Pearson of the
  unstandardised scores; standardised in brackets):

  | | selscan v2.1 / v3.0.1 / tidygensel among themselves | hapbin vs the others | rehh vs the others |
  |---|---|---|---|
  | iHS (5,574 loci) | ≥ 0.99999 | 0.9999 (0.999) | 0.995 (0.989) |
  | XP-EHH (12,885 loci) | ≥ 0.9996 (1.0000 with IMPUTE input) | 0.99995 | 0.927 |
  | unphased iHS / XP-EHH | 0.84-1.0 | — | 0.03-0.07 (a different statistic) |

  rehh's lower XP-EHH correlation is expected: it integrates each population
  against its own cutoff, where selscan and tidygensel stop at the pooled one.

**Findings of the test pipeline** (all now handled by the scripts, and worth
knowing for the paper):

1. **selscan v3.0.1 gives different phased XP results from VCF input than
   from `.hap` or `--thap` input** on the same data. On selscan's own example2
   data (2 × 124 haplotypes, 12,920 loci), the VCF reader drops 10 loci
   (every one with a pooled allele count of exactly half the haplotypes; its
   log says "45 loci removed due to duplicate positions" although no position
   is duplicated) and 21 % of the remaining XP-EHH values change; `.hap` and
   `--thap` agree exactly with each other and with tidygensel and selscan
   v2.0. Single-population iHS is identical across inputs. The paper's runs
   (and ours, for timing) use VCF input. Hence the accuracy reference is
   selscan v3.0.1 on IMPUTE input (`selscan3_thap`), with the VCF runs
   compared as well. To report to the selscan authors.
2. **selscan v2.1's XP-EHH ignores the genetic map**: with `--map` its
   integrals are in bp (10^6 times v3.0.1's on the example data). This is the
   bug listed as fixed in v2.1.1's release notes. On the example data, whose
   genetic map is almost proportional to physical position, it changes the
   6th digit of 41 % of the scores (r = 1.0000); with a real recombination
   map the difference will be larger. Another reason to consider v2.1.1
   (Q16).
3. **selscan v2.1's XP statistics fail with `.hap` or `--thap` input**: it
   applies `--skip-low-freq` to each population separately and then refuses
   the two different locus sets. VCF input (ours) works.
4. selscan v2.1 writes iHS and nSL outputs without a header and without the
   chr column (as v2.0), and reports pooled-monomorphic XP cores (as v2.0);
   hapbin v1.3.0's output columns differ from its current source. The readers
   handle all of these.

Not tested, for want of the software or the data: the `bcftools`/`vcftools`
steps (02, the hapbin input preparation in `lib/impute.sh`; not installed
here, so the test data bypass them), msprime (04), the vcfR reader of rehh,
the SLURM submission, selscan v2.0.3, and anything at full scale.

---

## 10. Decisions and open questions

### Decided (answers of 3 November)

* **Q9 → both times.** Total and scan-only time for every tool in every
  table; the `gen_tibble` build (and hapbin's input preparation) on rows of
  their own.
* **Q10 → allocated memory first.** Peak `RssAnon` leads, `/usr/bin/time -v`
  peak RSS beside it, with a footnote on the memory-mapped page cache.
* **Q11 → rehh and hapbin are in**, timed as in the paper, with the 48 hour
  cap, and in the cross-tool accuracy comparison.
* **Q12 → selscan versions.** v2.1 (as in the paper) and v3.0.1 (latest) are
  both timed, side by side; v3.0.1 (and optionally v2.0.3) is the accuracy
  reference.
* **Q14 → `--trunc-ok`** throughout the timing runs; accuracy with and
  without it.

### For the selscan authors (to make the replication exact)

* **Q1.** Which releases exactly? The paper cites Lowy-Gallego et al. (2019)
  *and* "release 20130502"; the lift-over of 20130502 has been withdrawn, and
  the GRCh38 phased call set of Lowy-Gallego has 2,548 samples, not 2,504.
  Which file gives 3,202 individuals for chr19/chr6, the 2020 or the 2022
  NYGC phased panel?
* **Q2.** The command lines in section S5 use `--pmap`, i.e. no genetic map.
  Were all the iHS, iHH12 and XP-EHH timings produced with physical
  positions? (It barely changes the run time but it changes the values.)
* **Q3.** Table 1's "1 B" sites for the neutral simulation: is this the
  sequence length (1 Gb), as the 1.2 M sites with MAF ≥ 0.05 suggest? And
  what Ne was used (10,000)?
* **Q4.** The scaling simulations "use the same parameters" but have 11-12 K
  filtered sites, which 1 Gb cannot give. What sequence length?
* **Q5.** `s = 0.25` and `dt = 1e-6` in msprime's parameterisation (msprime's
  `s` is half of discoal's)?
* **Q6.** Were the 698 related individuals of the 3,202-sample panel kept?
  Relatives inflate haplotype homozygosity.
* **Q7.** "Sites present in both populations" for CEU/CHB: the intersection of
  the VCF records, or the sites segregating in the pooled sample? Table 5
  reports 4.8 M against Table 1's 6.2 M for chr1.
* **Q8.** Do the reported times include reading and parsing the input?
* **Q18.** Which dataset is Table 4 (its selscan v2.1 phased numbers are
  chr19's in Table 2, but its rehh and selscan v2.0 numbers are not), and how
  many threads in Table 5? We assume chr19 and 16.
* **Q19.** Was hapbin given the MAF-filtered data (as for the neutral
  simulation) or the full data on the other datasets? And which rehh VCF
  reader did the memory numbers come from (the S5 command says vcfR)?
* **Q24. To report:** selscan v3.0.1's VCF reader changes phased XP results
  (section 9, finding 1); v2.1's XP-EHH ignores `--map` (fixed in v2.1.1),
  and its XP statistics fail on `.hap`/`--thap` input (finding 3).

### For us, before running

* **Q16. selscan v2.1 or v2.1.1?** The paper's Data Availability statement
  says v2.1.1 was used. v2.1.1 fixes MAF edge cases, low minor allele counts,
  and XP-EHH ignoring the genetic map in v2.1. We build the tag `v2.1` as
  asked; `SELSCAN21_TAG=v2.1.1` switches. On the example data v2.1 scores
  4,781 iHS loci where v3.0.1 scores 4,782.
* **Q17. rehh's VCF reader**: `data.table` (rehh's default; the fairer
  choice; our default) or `vcfR` (the paper's, which explains its
  275-734 GB)? Time both on chr19?
* **Q20. hapbin's input**: MAF-pre-filtered (same haplotypes as selscan and
  tidygensel; our default) or the full data (the paper, except for the
  neutral simulation; `HAPBIN_PREFILTER=0`)? And text `.hap` (the paper) or
  binary `.hapbin` (`HAPBIN_FORMAT=hapbin`, 16x less disk, faster to load)?
* **Q21. Cells where the paper reports rehh did not finish in 48 hours**:
  skipped by default (they would spend ~10 node-days to reproduce
  asterisks); `REHH_ALL_CELLS=1` runs them, each stopped at 48 hours.
* **Q22. Cross-tool accuracy and the map.** rehh can only integrate over
  physical distance. With `MAP_MODE=genetic` its correlations with the others
  are depressed by the map, not the algorithm. Suggestion: one extra, cheap
  pass of the cross-tool comparison with `MAP_MODE=physical` on chr19 and
  xp_chr1 at 16 threads (the paper's own setting).
* **Q26. The small datasets. Answered by the pilot** (section 9): chr19 stays
  at 5 Mb, chr1 went from 5 Mb to 50 Mb. What is left to decide is
  presentation, not size: whether the paper reports the two tiers as one
  table or two.
* **Q27. hapbin's input on the small datasets. Answered by the pilot**
  (section 9): keep `HAPBIN_PREFILTER=1`.
* **Q13.** The phased VCF importer: the benchmark needs it to stream 6.2 M
  sites × 3,202 samples into a backing file. Its time is reported on its own
  row; should it also be shown amortised over the statistics computed from
  one `gen_tibble`?
* **Q15.** Repeats: 2-3 per cell (1 for rehh and hapbin). Is the minimum the
  right summary, or should the spread be reported?
* **Q23.** Table 3 (multi-parameter runs: 5 MAF × 2 cutoffs on chr1) is not
  replicated. tidygensel's equivalent is one `gen_tibble` and ten calls; worth
  adding, as it is exactly the use case where not re-reading the input pays?
* **Q25. selscan's input for timing**: VCF, as in the paper (and as users
  run it), although its VCF reader is the one with the XP discrepancy. Should
  selscan v3.0.1 also be timed on IMPUTE input (it parses faster than VCF and
  would make its "total" time smaller)? The accuracy runs already produce
  those outputs; timing them would add ~1 node-day.
