# tidygensel: progress

Newest entry first. Never rewrite old entries.

## 2026-12-19, evening (laptopX1gen14): #62 and #63 merged; no analysis of selscan's speed

- **Andrea:** say only that selscan 3.2 is slower, without explaining why, and rewrite the history so that no commit explains it; then merge #62, and bring the README and articles to `main` without a version change.
- **#62** rewritten (two commits replaced, force-pushed), merged into `dev` (56b7750, 0.1.4.9001). **#63** copied the README and `vignettes/articles/benchmark*` from `dev` to `main` (ab3c53c); both websites show selscan 3.2.
- **Branches:** every merged branch and worktree deleted in tidygensel and gensel, locally, on manica01 and on GitHub; the laptop's checkout is on `dev`. Kept: `notes/speed-leads` (local).

## 2026-12-19, afternoon (laptopX1gen14): selscan 3.2 in the README and the article (#62)

- **Andrea:** add selscan 3.2's numbers to the README and the benchmark article, with a note that it adopts our PBWT algorithm; all in #62.
- **#62:** `bench/selscan32` merged in (scripts, results, `benchmark_selscan32.md`); the collector takes the run `selscan32`; the article shows "selscan 3.1" and "selscan 3.2" as two tools (speed-ups still over 3.1) and has a section "What does selscan 3.2 change?"; the README has a selscan v3.2.0 column in its three tables and a note.
- **Headline:** selscan 3.2 runs 4.4x faster than 3.1 (median; 2.0-38x), but gensel is still 9.6x faster than selscan 3.2 (3.0-14x).

## 2026-12-19 (laptopX1gen14 + manica01): releases 0.1.3 and 0.1.4, retime5, selscan 3.2

- **Andrea:** release before re-timing; then 0.1.4, so that nobody gets gensel 0.1.3's Windows bug; re-time gensel's workflow steps too; update the outdated R packages first; the paper is submitted, so only the article and the README change.
- **Releases:** tidygensel 0.1.3 (#58, #59) and 0.1.4 (#60, #61; no code change); gensel 0.1.3 (gensel#17, #18) and 0.1.4 (gensel#20, #21: the Windows overwrite fix, a `NEWS.md`). gensel#19: CI on Linux, macOS and Windows, and release binaries (GitHub Release assets; macOS 13.3 or later, Andrea). gensel#22/#23: the README links the 0.1.4 binaries in Installation (Andrea), and pushes to `main` leave a published release alone.
- **retime5** (manica01, 07:08-09:33, `bench/retime5`): tidygensel 0.1.4 and gensel 0.1.4, every cell, extension experiment and both workflows (`WF_TOOLS`); 155/155 and 62/62 outputs identical. Against 0.1.1/0.1.0, cells >5 s take a median 0.83x/0.80x of their old time; 8 threads, 38 analyses: tidygensel run 8.0-380x selscan 3.1 (median 27), gensel 12-520x (median 36). Article data and README updated: #62 (paper untouched).
- **selscan 3.2** (09:33-11:50): timed as a separate tool, `selscan32`, on selscan 3.1's cells, the extension experiment and the workflows; outputs identical to 3.1's or in the last digit. Its results and numbers are on the local branch `bench/selscan32` only (Andrea), in `dev_notes/benchmark_selscan32.md` there.
- **Topic document:** `benchmark_2026-12.md` (retime5, decisions of 19 December).

## 2026-12-19 (laptopX1gen14 + manica01): speed work merged (#49-#56, gensel#16)

- **Andrea (18 Dec):** review and merge the speed drafts (#49-#53, merged 18 Dec), then chase the curve side overnight; hand the packed-bits leads to the gensel session and bring it all together. 19 Dec: merge #54, then the others.
- **tidygensel `dev` 0.1.2.9008:** #54 (curves and allele counts: XP-EHH + XP-nSL -13% at 1 thread, -8% at 8, 1000 Genomes chr1), #55 (packed input of the kernel), #56 (rare-allele update; its macOS arm64 build fixed in aaed225: an AVX2 function outside its guard). Each with identical outputs; suite 2369; ctest 20/20 Release/ASan/UBSan.
- **gensel `dev`:** gensel#16 (packed genotypes, peak memory 2.2-3.6x lower; faster reader, scale_500k at 8 threads 10.2 to 6.3 s), submodule at d21bffe; 34/34 whole-run result files identical on manica01.
- **Large samples (laptop, 100k haplotypes):** iHS + nSL + iHH12 -26% against 0.1.2.9005.
- **Leads:** those above ~3% are done; the small ones left, and all tried and dropped, are in `speed_leads.md` on the local branch `notes/speed-leads` (Andrea: keep it local).
- **Next (Andrea):** re-time tidygensel and gensel on a quiet manica01 (retime5; handover, task 1).

## 2026-12-18 (laptopX1gen14): release 0.1.2 of tidygensel and gensel

- **Andrea:** bring in all the PRs, then release 0.1.2 from `dev` into `main`, tidygensel first, then gensel with the right pins.
- **Merged into `dev` first:** tidygensel #46 (shared EHH curves, 0.1.1.9010); gensel#13 (parameter sets in one run: `ihs,ihs:maf=0.01`, `--multi-param` in selscan's format; 0.1.1.9004; submodule at 79a9d48). No PR left open in either repository.
- **Release:** tidygensel `release/0.1.2` (from `dev`, `main` merged in with no changes) into `main`; gensel `main` 0.1.2 with its submodule at that release; both `dev` to 0.1.2.9000.

## 2026-12-18 (laptopX1gen14): joint curves (`feat/joint-curves`)

- **Andrea:** after #45 and gensel#11 merged, explore joint curves; then open the PR.
- **tidygensel `feat/joint-curves`** (from dev bac66b6): f8fc01b iHS and nSL share the curves of a core; 7426dce XP-EHH and XP-nSL too; a test that fails if a scorer reuses a too-short curve. Version 0.1.1.9010.
- **Checks:** 88 combined variants and `save_outputs.R` identical to `dev`; suite passed; gensel ctest 17/17 against the branch.
- **Speed (laptop, 8000 haplotypes):** iHS+nSL 2.46 to 1.63 s (iHS alone 1.55), XP pair 5.79 to 4.49 s (XP-EHH alone 4.40); single statistics unchanged; gensel all four 2.77 to 2.10 s.
- **Andrea:** gensel should also take several parameter sets in one run, both on the command line and as selscan's `--multi-param` file (next gensel PR).
- Topic document: `joint_curves.md`.

## 2026-12-18 (laptopX1gen14): several statistics in one sweep (`feat/multi-stat`)

- **Andrea:** a syntax and implementation computing several statistics in one PBWT sweep, in tidygensel and gensel; decisions on the API (named list, `stat_*()` specs, sweep only, passes by maf/map) in `multi_stat.md`.
- **tidygensel `feat/multi-stat`** (from dev 88bc005): 985a644 kernel scorers, one sweep loop; d87b7c9 `loci_ehh_stats()`; version 0.1.1.9009. Outputs identical to `dev`; suite 2138 passed.
- **gensel `feat/multi-stat`** (from dev 05c0f53): 6ec7433 `gensel ihs,nsl,ihh12`, `--max-extend-nsl`; ed50320 mixed runs (`ihs,nsl,xpehh,xpnsl`); ctest 17/17 with byte-identity tests.
- **Speed (laptop; Andrea: a few checks, no large benchmark):** R iHS+nSL+iHH12 22-26% faster than separate calls, XP pair 31%; gensel 34-57%; single statistics unchanged in both.
- **selscan 3.1** shares only the loading across statistics (read from source).

## 2026-12-16 (laptopX1gen14): gensel#8 and gensel#9 merged; README leads with total times

- **Andrea:** merge both into gensel's `dev`; the README's section Speed should lead with total times, as the paper and the article.
- **gensel:** #9 (0.1.0.9001), then #8 (0.1.0.9002). Before merging, both together: ctest 11/11; outputs byte-identical to `dev` at 0.1.0.9000 on the simulated chr19 (iHS and nSL in 26 populations, iHS in all samples; 1 and 8 threads).
- **README** (`main`; `dev` as 0.1.1.9006): total times, many populations, then scan times; same numbers.
- **gensel cleaned up (Andrea):** only `main` and `dev` are left; the worktrees and files of #9 deleted on laptopX1gen14 (681 MB) and manica01 (21 MB), after checking that the timings and the prototype's commits are in `speed_2026-12/`. The code of the dropped experiments, so far only in a worktree, is now in `reader_serial/dropped_experiments.patch`.

## 2026-12-16 (laptopX1gen14): the benchmark article merged (#33)

- **Andrea:** focus on full times, as in the paper, to keep the benchmark simple; scan times in the detailed part; then merge, and move to `dev`.
- **Done:** #33 merged into `main`, and `main` into `dev`. Total times over the same 38 analyses as the paper and the README (same medians: 25, 27, 6.7); scan times and the extension experiment under "Detailed results".
- **Open:** the README's section Speed still starts with the scan times.

## 2026-12-16 (laptopX1gen14): branches merged and deleted; the website public

- **Asked (Andrea):** bring in the docs branches, also to `main`; the speed-up belongs to `dev`; delete the old branches; public pages.
- **Merged into `dev`:** #30 (with Jiaxu's later paper edits and the R-universe link of `main`; 0.1.1.9003), #31 (notes), #21 (grouped results in C++; conflicts only in the version, NEWS and the notes; 0.1.1.9004).
- **`main`:** `dev_notes/`, copied from `dev`, and the README's mention of gensel. The other docs that differ (README's example, vignettes, `ehh_decay()`'s help) describe #26's code and wait for the next release.
- **Website:** GitHub Pages serves `pkgdown-site` (root): `main` at the root, `dev` in `dev/`. The repository was already public.
- **README** (`main` and `dev`, 0.1.1.9005): the opening section points to gensel (Andrea).
- **Benchmark article** (#33, into `main`, for review): Andrea found it table heavy; now figures and simple descriptions first, as in tidygenclust, with the tables further down.
- **Deleted:** every merged branch; `docs/benchmark-article` and `notes/gensel-reader` had one commit each outside `main` and `dev`, carried by #29 and superseded by #31.

## 2026-12-11 (laptopX1gen14): the overlapping reader left as an experiment

- **Andrea:** leave it (no clean version, no full pipeline): the prototype's ~6% at 8 threads is below the 10% bar. Recorded in `speed_2026-12.md` (decisions table, the prototype's section; its open question removed).
- **Cleanup:** the prototype's worktree `wt_proto` and branch `proto/reader-pipeline` deleted (its two commits are in `speed_2026-12/reader_pipeline/patches/`, identical patch ids); manica01's `proto_2026-12-10` and `proto2_2026-12-10` deleted (results identical to `reader_pipeline/run1/` and `run2/`).

## 2026-12-10 (laptopX1gen14, manica01): a prototype of the overlapping reader

- **Andrea:** how fragile would overlapping decompression and decoding be; then: prototype it (and will install clang for ThreadSanitizer).
- **Prototype** (gensel `proto/reader-pipeline`, local; patches in `speed_2026-12/reader_pipeline/patches/`): in the decoding region, the threads go on to decompress the next chunk while the main thread commits the batch; then the matrix's pages made ready before the region. Outputs identical; new tests over many chunks and for errors deep in the file.
- **manica01:** chr1 at 8 threads 4.54 to 4.26 s (~6%), chr19 1.71 to 1.62 s; 2-3% at 4 threads, nothing at 2. Below the 10% bar: the region is limited by decoding and decompressing themselves.
- **Open (Andrea):** a clean version, the full pipeline, or leave it; `speed_2026-12.md`.

## 2026-12-10 (laptopX1gen14, manica01): gensel's reader, its serial steps (gensel#9)

- **Asked by Andrea:** any speed lead left in tidygensel or gensel? gensel's reader: at 8 threads it read chr1 as if 2 of its 3.4 s ran on one thread. tidygensel's gap to gensel is its allele-count pass and R's garbage collections (the locus names, not the alleles: tidypopgen stores alleles as character from both bed and VCF).
- **gensel#9** (`perf/reader-serial`, into `dev`, 0.1.0.9001): the matrix's pages prepared ahead (`MADV_POPULATE_WRITE`), the map parsed in parallel and sorted only if needed, BGZF blocks decompressed from an `mmap`. Outputs identical; ctest 11/11.
- **manica01** (after retime4, other sessions held): chr1 ihs at 8 threads 5.22 to 4.52 s (read 3.44 to 2.74); chr19 1.93 to 1.70 s; 1 thread 2-3%. Details: `speed_2026-12.md`, raw data `speed_2026-12/reader_serial/`.
- **Dropped:** transparent huge pages, parallel copies of small batches, a larger stdio buffer.
- **Discussed, not decided:** pipelining the reader (decompress the next chunk while this one is decoded): prototype first; the fused-region design is the less fragile one.
- Notes on `notes/gensel-reader-dev`, rebased onto #30 (`merge/main-into-dev`) at tidygensel-32's request, as a PR into `dev` (Andrea agreed); the first push, `notes/gensel-reader`, is superseded.

## 2026-12-10 (laptopX1): `main` merged into `dev`

- #27 merged into `main` (Andrea, 08:08), then #28, #29 and Jiaxu's paper commits. Branch `merge/main-into-dev` (from `dev`, 0.1.1.9002 after #26) merges `main`: conflicts only in `progress.md` and `summary.md`, both sides kept. Version 0.1.1.9003 (the README is in the built package). PR #30 into `dev`, for Andrea to merge.

## 2026-12-10 (manica01): #28 merged; README's phased encoding as a table (#29)

- **Done:** #28 merged into `main` (`4a7d18e`), with Andrea's edits to the paper's introduction and the README, and the typo fix.
- **#29** (`docs/readme-phased`, into `main`): Andrea found the README's phased codes incoherent. They match tidypopgen's encoding, but bytes and `code_phased` dosages were two lists in one sentence; now a table (byte, genotype, dosage). Pipes escaped outside code spans: pandoc 3.1.3 prints `\|` inside them; checked with pandoc and GitHub's renderer.
- `docs/benchmark-article` on origin has one commit after #28's merge (the same README change, carried by #29): delete the branch.

## 2026-12-10 (manica01): the benchmark article reads one set of results

- **Andrea:** clean up the benchmark article on `main`: no generations of runs, only the latest, with the versions used. #27 (retime4) was merged into `main` first (`57baffb`).
- **Done** on `docs/benchmark-article`, PR #28 into `main` (`544ee10`): `dev_notes/benchmark/collect_article_results.R` merges the runs into one set of files in `vignettes/articles/benchmark_results/` (each cell from the latest run that timed it; stops on two versions of a tool; `versions.tsv`, `machine_info.txt`); the article reads only those, names the versions, and drops the run history and the pending fallbacks.
- **Checked:** every rendered table identical to `main`'s; 282 timing cells equal; only the legend order of the sample-size figure changed. The paper and the README are unchanged.
- **Noticed:** an edit to `paper/tidygensel_mbe.qmd` (08:09, staged in the main checkout, not ours; typo "provie") was left as it was, not committed.

## 2026-12-10 (laptopX1gen14): new example data with a sweep; `ehh_decay()` returns `chromosome` (#26)

- **Asked (Andrea):** a better dataset for the vignettes, under 5 MB, simulated if needed (the iHS plot was empty: all `ihs_std` NA on selscan's 2,000 loci); `ehh_decay()` should return `chromosome` so that `gt_lookup_loci()` takes it without a warning.
- **Done:** #26 (`vignette/example-data`, version 0.1.1.9002). msprime 1.3.3: two populations of 50 individuals, split 2,000 generations ago (Ne 10,000), 4 Mb, r 1e-8, mu 1.25e-8, sweep in `pop1` at 2 Mb; 14,922 loci, 225 KB. Each population is simulated alone back to the split (msprime's sweeps need a single population), then together via `initial_state`.
- **Choice:** 8 settings tried (end frequency 0.6/0.7/0.8/0.9 x s 0.05/0.1, same seed); 0.8 and 0.05 gave the clearest iHS, nSL and XP-EHH peaks and a neutral-looking `pop2` (0.9 had a noisy iHS peak left of the site). Scripts and outputs deleted; rerun with `data-raw/example_data.py` (reproduces byte for byte on laptop and manica01).
- **Vignettes:** default 100 frequency bins; a 500 kb subset shows when to reduce `n_bins`; windows with `n_quantiles = 1` (40 windows per population); the text notes the top windows of neutral `pop2`.
## 2026-12-10 (laptopX1, manica01): retime4 done; the numbers of 0.1.1

- **retime4** ran 03:58-05:31 on manica01 (paused once before any timing, at Andrea's request, to check tidypopgen: `cc72855`, #283, was already the newest `dev`). No failures; tidygensel 0.1.1's 51 outputs identical to December's, the integer `name` aside. Another session's 30 s `zcat` at 04:44 overlapped six chr6 runs: none was an outlier.
- **Headline:** tidygensel's scans 19 to 820 times as fast as selscan's at 8 threads (median 38; was 16-690, median 31); import + run 2.7-91x (median 6.7), each further run 7.9-370x (median 25); loading chr1's `gen_tibble` 5.0 s to 1.3 s; workflows 19 s and 22 s (were 26 s and 25 s).
- **Updated** on `bench/retime4` (`9ae63b3`): README tables, the article (`benchmark_results/retime4/`, text), the paper (renders; every number from `bench_results.R`; the identity sentence), `benchmark_2026-12.md`.
- **Decision (Andrea):** future benchmarks ask Andrea to close noisy desktop programs (Zoom used ~10% of a core on manica01) and ask other sessions to stay off the machine entirely; added to `~/.claude/CLAUDE.md`.

## 2026-12-10 (laptopX1, manica01): 0.1.1 released; retime4 started

- **Done:** #25 merged (`af15dc2`): `main` is 0.1.1 (#24 closed with it); `dev` fast-forwarded and bumped to 0.1.1.9000 (`9f015e3`).
- **retime4** (branch `bench/retime4`): tidygensel 0.1.1 alone, VCFs read with `names_as_int = TRUE`, tidypopgen `cc72855` (dev, #283's faster reader); smoke test on chr19_small: integer names, outputs identical to December's apart from the names. Started 03:55 on manica01.
- **Scripts:** `lib/phased_vcf.R` (NAMES_AS_INT), `run_retime.sh` (RUN_GENSEL, TG_BUILD_PINNED, EXT_TOOLS), `compare_retime.R` (names), `paper/R/bench_results.R` and the article (retime4's tidygensel rows replace the earlier ones).

## 2026-12-10 (laptopX1gen14, manica01): grouped scans faster in tidygensel (#21) and gensel (gensel#8)

- **Asked (Andrea, 9 December evening):** find speed-ups not yet discussed, on examples large enough to matter, test them, ready by 5am.
- **Found:** with many groups the scan itself was not the limit: on chr19 by population (3,202 individuals, 26 populations, 1.4 million loci) a third of `loci_ihs()` was serial R code binding the 36 million rows of results, and in gensel the rows of the populations were formatted and written one population after the other.
- **Done:** tidygensel #21 (`perf/group-results`, version 0.0.0.9009): `ehh_results_groups_cpp()` fills the columns of all the groups in parallel. gensel#8 (`perf/parallel-outputs`): the two output loops run in parallel over the populations. Outputs identical (tidygensel: full results of 4 scans; gensel: 26 files byte for byte).
- **Numbers (manica01, 8 P-cores, chr19 by population):** `loci_ihs()` 4.76 to 3.62 s (first call of a session 6.4 to 4.8 s), `loci_nsl()` 4.16 to 2.97 s; gensel's whole run, iHS 6.19 to 4.63 s, nSL 5.59 to 3.89 s.
- **Tried and dropped:** compiler flags (AVX2, -O3), allele counts over runs of rows, huge pages for the results. Measured: integer names of loci cut `gt_load()` of chr19 from 1.5 to 0.35 s (laptop).
- **Notes changed:** `speed_2026-12.md` (section "Grouped scans"), `speed_2026-12/group_results/`.

## 2026-12-10 (laptopX1): #20 and #23 merged; release 0.1.1; re-time decided

- **Decision (Andrea):** merge #20 and #23 into `dev`, release `dev` to `main` as 0.1.1, then re-time tidygensel 0.1.1 with integer locus names and update the numbers on `main` (this replaces the decision not to re-time); #21 stays on `dev` with the new speed-ups.
- **Done:** #20 (`6534cb1`) and #23 (`ef636d5`) merged into `dev`; `release/0.1.1` (version 0.1.1) opened into `main`.

## 2026-12-10 (laptopX1): release 0.1.0 and a `dev` branch, in tidygensel and gensel

- **Decision (Andrea):** tidygensel goes to 0.1.0 on `main`, and development moves to a new branch `dev` at 0.1.0.9000; the same for gensel; open PRs target `dev`.
- **tidygensel:** #24 (`release/0.1.0`): version 0.1.0, NEWS heading, and the pkgdown workflow for `dev` (`dev_branch <- "dev"`, triggers on `dev`; the MAKEFLAGS and Ncpus settings kept). Merging it was refused to Claude by the permission check: for Andrea. `dev` (`8d661aa`) branches from #24's commit with 0.1.0.9000. #20, #21 and #23 retargeted to `dev`; #20 and #21 now conflict in DESCRIPTION and NEWS.md (versions to redo: 0.1.0.9001, 0.1.0.9002).
- **gensel:** `main` was already 0.1.0 (CMakeLists.txt); `dev` (`c8d9ab6`) at 0.1.0.9000; gensel#8 retargeted to `dev`.
- **Notes changed:** `summary.md`, `handover.md` (branch model, tasks).

## 2026-12-10 (laptopX1): the paper's affiliations; benchmark files kept

- **Paper:** Jiaxu Han's affiliation is the Department of Zoology, as Andrea's (Andrea); the TODOs removed. Branch `paper/affiliation`.
- **Decision (Andrea):** keep the benchmark files on manica01 (`~/project_temp/claude/tidygensel/bench`, 236 GB, and the checkouts `~/git/tidygensel_retime`, `~/git/tidygensel_maprerun`): the benchmark will be updated at some point.
- **Notes changed:** `summary.md`, `handover.md` (versions of #20 and #21: merge #20 first).

## 2026-12-10 (laptopX1): the benchmark PRs merged; Jiaxu Han an author of the paper

- **Merged (Andrea asked):** #13 (`33abe80`), #15 (`d5ce8e7`), #14 (`5d103eb`), #9 (`9b581af`), then #22 after `main` was merged into it. No version bumps: none changes the package's code (as for #8 and #10). Commits that touch only docs skip CI (`[skip ci]`; Andrea). The website's article and the README now show the final benchmark.
- **Paper:** Jiaxu Han first author, Andrea Manica last and corresponding (Andrea; first set the other way round, then swapped). Jiaxu Han's affiliation is given as the Department of Zoology, with a TODO to check it.
- **Notes changed:** `summary.md`, `handover.md` (branches, tasks renumbered).

## 2026-12-10 (laptopX1): no re-time with integer locus names

- **Decision (Andrea):** no re-time of tidygensel with integer locus names (`names_as_int = TRUE`) or after #21: "the numbers are good enough for the current paper". The paper, article and README keep retime2, retime2s and retime3 (character names, `75184b5`).
- **Found:** #21 fails to compile on R 4.6 (`DATAPTR()` in `src/ehh_results_rcpp.cpp:425` is no longer in R's API; R 4.5 and manica01's R 4.5.2 compile it). Noted in the handover (task 2); the speed session told.
- **Notes changed:** `summary.md`, `handover.md`, `benchmark_2026-12.md` (open questions).

## 2026-12-10 (laptopX1, manica01): retime3, and the benchmark in the paper (#22), the article (#9) and the README (#14)

- **Done:** retime3 on manica01 (22:07 to 00:18, no failed phase): tidygensel's import pinned at 1 and 8 threads on 13 datasets, selscan, rehh and hapbin at 1 thread, selscan's extension runs, tidygensel's part of the workflows with the import pinned. Every timing of the paper, article and README now comes from retime2, retime2s and retime3 (one pinned series, 9 and 10 December).
- **Where:** results in `dev_notes/benchmark/desktop_2026-12_retime3/` (#15); paper #22 (opened: Results, the implementation as benchmarked at `75184b5`, the mean extensions, the development history, the XP check); article #9 (ready for review); README #14. All five benchmark PRs merge in any order.
- **Headline:** scans at 8 threads over 38 analyses: tidygensel 16-690x faster than selscan (median 31), gensel 15-1,700x (median 59); tidygensel's import of chr1 23 s at 8 threads (47 s at 1); a single analysis, import included, 2.0-77x faster (median 5.0).
- **Found:** the extension figure's caption ("tidygensel hardly at all") was wrong for nSL: over a 96-fold range of T bar, its time per core grows 3.1-fold (selscan 134-fold); now given in numbers. retime3's `machine_info.txt` misdescribed selscan's runs (fixed, `e3bd98c`).
- **Merged `main` into #22:** Jiaxu's edits to section 2 (`702e960`) conflicted in the Parallelism paragraph (they described the earlier serial pass); kept the 75184b5 description, with their detail of equal divergences.
- **Decisions (Andrea, 2026-12-09):** every number pinned and from one series of runs.
- **Notes changed:** `benchmark_2026-12.md` (new), `implementation.md` (2.8: independent warm-up chunks), `summary.md`, `handover.md`, `README.md`.

## 2026-12-09 (laptopX1gen14): tests of the handover from tidypopgen's VCF reader (#19, open); old branches deleted

- **Done:** Ported the tests of the unmerged branch `phased_tibble` (November 2026) to `gen_tibble(phased = TRUE)`: `tests/testthat/test-tidypopgen_handover.R` (25 expectations): a phased VCF read by tidypopgen, the same VCF read unphased, two VCFs merged with `rbind()` and a `gt_as_vcf()` round trip give the same scans as the matrix of haplotypes, and match selscan v3.1.0. Until now no test read a VCF.
- **Where:** `test/tidypopgen-handover`, PR #19 (open, CI green, version 0.0.0.9007, tests only): for Andrea to merge.
- **Deleted on origin (Andrea agreed):** `phased_tibble` (tip `a2403e3`) and `ccr-b9133e3a-zzy7vf` (tip `0145fbf`, the first commit of `phased_tibble`); the rest of their content was superseded on `main`.
- **Notes changed:** `summary.md`, `handover.md`.

## 2026-12-09 (laptopX1gen14, manica01): very large samples documented (#18, gensel#7); the article's second re-time

- **Done:** Merged #18 (`653ecd7`, version 0.0.0.9006, CI green) and gensel#7 (`0e06e7b`): `n_cores` and gensel's `--threads` say that past about 300,000 haplotypes fewer threads can be faster. Documentation only: gensel's pin stays at `75184b5`.
- **Re-time (the article's session, `retime2`):** tidygensel `75184b5`, gensel `9f0ca14`, tidypopgen `0fb0023`, 1 and 8 threads on the P-cores; all 116 outputs identical to December's. Data: `bench-workflows@fb5bf67`, `dev_notes/benchmark/desktop_2026-12_retime2/`.
- **Headline:** scans of a data set summed over its statistics, 8 threads: chr1 gensel 8.1 s, tidygensel 20.0 s, selscan 643 s; scale_500k 7.1, 9.2 and 582 s. scale_500k phased iHS at 1/4/8 threads: gensel 10.2/3.6/5.6 s, tidygensel 12.2/4.2/7.2 s (4 threads fastest, as the kernel timings predicted); unphased keeps scaling (tidygensel 11.3/3.5/2.0 s).
- **Decisions (Andrea):** a note rather than a cap in the kernel, since the best number depends on the machine and the data; merge the two PRs once the re-time is in.
- **Notes changed:** `summary.md`, `handover.md`, `speed_2026-12.md`.

## 2026-12-09 (manica01, laptopX1gen14): #17 merged, desktop timings of the kernel with very large samples

- **Done:** Timed the kernel alone on manica01 (December's pin, main before and with #17; 20,000 to 500,000 haplotypes). #17: iHS at 500,000 haplotypes 17.0 to 10.35 s on 1 thread, 7.05 to 6.55 s on 8; at 100,000, 0.50 to 0.35 s on 8. Merged #17 (`75184b5`, CI green); gensel pinned to it (gensel#6, `9f0ca14`, merged by the article's session).
- **Found:** #16 was 10-15% slower on one thread on manica01 (recovered by #17); 16 threads with the E-cores are slower than 8 P-cores from 200,000 haplotypes; at 8 threads the chunks fall off a cache cliff between 300,000 and 400,000 haplotypes, where 4-6 threads are faster. `gen_tibble()` on chr1 is not slower after tidypopgen#281 (half its CPU is zlib).
- **Decisions (Andrea):** merge #17 if it helps speed; small one-thread losses are fine if several threads gain, never the reverse; time on up to 8 P-cores, and run the whole article benchmark on 8 cores rather than 16.
- **Open:** a cap on concurrent chunks for more than about 300,000 haplotypes, or a note in the documentation (Andrea).
- **Notes changed:** `speed_2026-12.md` (section "Very large samples on manica01"), `speed_2026-12/large_samples/desktop/`.

## 2026-12-09 (laptopX1gen14): kernel for very large samples (#17)

- **Done:** Profiled the kernel alone on 500,000 simulated haplotypes; SSE2 edge selection and alleles packed into bits for the PBWT update: iHS 20.2 to 12.6 s on 1 thread, 7.2 to 4.6 s on 4, identical outputs, tests 1953/0. Parallelism within a locus prototyped and dropped (slower than the chunks).
- **Where:** `perf/kernel-large-samples` (`37eed5d`), PR #17 (open), version 0.0.0.9005. Prototype on `perf/within-locus` (local only).
- **Decisions:** try the memory-traffic changes, and wait for manica01's benchmark to finish before any desktop run (Andrea).
- **Notes changed:** `speed_2026-12.md` (section "Very large samples"), `speed_2026-12/large_samples/`.

## 2026-12-09 (laptopX1gen14): speed review merged

- **Done:** Merged tidygensel #16 (`e584e72`), tidypopgen#281 (squash into `dev`, `0fb0023`) and gensel#5 (`1446bca`), all CI green (gensel has no CI: `ctest` 11/11 after pinning its core to `e584e72`, which changes no code it builds). Corrected #281's comment on libdeflate (its trial used 1.23 without padding).
- **Decisions:** merge all three and update the benchmarks (Andrea); the benchmark article's session re-times them on manica01.
- **Notes changed:** `summary.md`, `handover.md`, `speed_2026-12.md`.

## 2026-12-09 (laptopX1gen14, manica01): speed review of tidygensel, gensel and the VCF readers

- **Done:** Merged #12 (CI green) and pinned gensel to it (gensel#4). Profiled whole runs at full scale (chr19, 3202 x 1.4M; xp_chr1; scale_500k) and sped up three code bases, all outputs identical:
  - **tidygensel #16** (`perf/scan2`, agent B): SSE2 counts and per-locus preparation in C++, so fewer R garbage collections; loci_ihs at 8 threads 1.29 to 0.97 s.
  - **gensel#5** (`perf/reader`): libdeflate 1.27 bundled, SIMD decoding, less serial work; chr19 ihs at 8 threads 4.49 to 1.91 s, at 1 thread 24.3 to 9.6 s.
  - **tidypopgen#281** (`perf/vcf-reader`, agent A): gen_tibble(chr19) 31.9 to 13.7 s at 1 thread, 6.6 to 3.2 s at 8.
- **Where:** tidygensel #16 (open), gensel#5 (open), tidypopgen#281 (into dev).
- **Decisions:** libdeflate as a git submodule of gensel (Andrea); no libdeflate in tidypopgen for now (Andrea, to think about).
- **Notes changed:** `speed_2026-12.md` (new), `README.md`, `handover.md`, `summary.md`.

## 2026-12-08 (laptopX1): alt stop, benchmark on v3.1.0 only, merged into main

- **Done:** With `alt = TRUE`, iHS and nSL now also stop once all
  haplotypes (individuals) are distinct, as selscan v3.1.0 (Andrea's
  decision): unphased `alt` now identical to v3.1.0 (iHS 3,175/3,175, nSL
  3,283/3,283; were 0/2,016). The benchmark runs only selscan v3.1.0
  (`selscan3` now means v3.1.0; `selscan21` dropped from `TOOLS`, Andrea's
  decision; `--thap` accuracy runs optional): a mini pipeline on selscan's
  example data gives every accuracy verdict OK. Full suite 1925 pass, 0
  fail. `selscan-3.1` merged into `main`; gensel's pin follows.
- **Where:** `selscan-3.1`: `fc2cbee`, `b0f604c`, and this update.
- **Notes changed:** `decisions.md` (section 2), `paper/benchmark/plan.md` (4.3).

## 2026-12-07 (laptopX1): selscan v3.1.0 becomes the reference

- **Done:** Ran selscan v3.1.0 (and v2.0.0, v3.0.1) on the example data and
  variants (gaps, `--alt`, `--keep-low-freq` with monomorphic loci, maf
  ties, XP from VCF). v3.1.0 adopted most of tidygensel's choices. Andrea
  decided to follow it on the three rules where it still differed: iHH12
  stops on EHH12; XP drops pooled-monomorphic loci; unphased nSL integrates
  the complementary curves until all individuals are distinct. tidygensel
  now matches v3.1.0 at every locus where EHH is defined. Fixtures and
  `test-selscan.R` include v3.1.0; full suite 1925 pass, 0 fail.
- **Where:** branch `selscan-3.1` (from `origin/main`): `236a0bf`, `1040a67`;
  paper on `paper/math-and-clarity`: `7c3eab0`. Nothing pushed (Andrea's request).
- **Open:** unphased `--alt` (selscan stops at all-distinct) not followed yet.
- **Notes changed:** `decisions.md` (section 2 update, section 7), `implementation.md`.

## 2026-12-06 to 2026-12-07 (laptopX1gen14 + manica01): paper review, #2 merged, manica01 benchmark launched

- **Done:** Full mathematical, code-consistency, Figure 1, and MBE editorial review of `paper/tidygensel_mbe.qmd` stored in `dev_notes/paper_review_2026-12.md`. Merged `main` into `benchmark`, ported `paper/benchmark/lib/phased_vcf.R` to `tidypopgen::gen_tibble(phased = TRUE)`, added optional CPU pinning (`PIN_CPUS_*`), added the $\bar{T}$ extension experiment (`09_extension.sh`, `09b_mean_extension.R`, `lib/mean_extension.cpp`), fixed `04_simulate.py` to stream `ts.write_vcf()` directly into `bgzip`, passed `make test-pipeline` (all 28 accuracy checks OK, confirming 2,200/2,200 unphased iHS identical to selscan v3.0.1), and merged `benchmark` into `main` (`64cc5cc`). Built all 6 tools and conda env on `manica01`, downloaded `PROFILE=ws` data, ran `sim_sweep`/`scale_10k`/`scale_50k`, and launched `dev_notes/benchmark/run_desktop.sh` in tmux `tidygensel_bench` (waits for `tidypopgen`'s overnight P-core benchmark to finish first).
- **Where:** `main`: `bc6b1e2`, `64cc5cc`, `cd0aade`, `87eedee`, and this update.
- **Notes changed:** `paper_review_2026-12.md`, `README.md`, `benchmark/run_desktop.sh`, `summary.md`, `handover.md`, `progress.md`.

## 2026-11-28 (laptopX1): tidypopgen dev, the website, notes in dev_notes/

- **Done:** `Remotes:` moved from tidypopgen's deleted `phased_tibble` branch
  to `dev`; phased data built with `gen_tibble(phased = TRUE)` (the
  re-export of `gen_tibble_phased()` dropped); grouped allele counts with
  `loci_alt_freq(type = "matrix")`. The pkgdown website, deployed to
  `pkgdown-site` by privatesite's workflow. The notes moved from the root
  and `dev/` to `dev_notes/`, with every path that names them.
- **Where:** `main`: `e739c6b`, `f1dd40a`, `610912e`, `f87cd07`, `53afa56`,
  and the notes commit; pushed.
- **Result:** 64 of 64 tests pass against tidypopgen `dev`; the website
  builds with no errors.
- **Notes changed:** all (new layout: `README.md`).

## 2026-11-03 to 2026-11-05 (laptopX1): earlier sessions

- Recorded before this log existed: the project and its state on 3 November
  in `project.md` (sections 3 and 4), the review and optimisation of
  `standalone` on 3 and 4 November in `standalone_review_2026-11.md`.
