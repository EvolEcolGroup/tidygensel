# Paper review: `paper/tidygensel_mbe.qmd` and `paper/R/fig_schematic.R`

Reviewed on 2026-12-06 (at `main` commit `c67cd4e`), against `src/ehh_core.cpp`,
`src/ehh_core.h`, `src/ehh_results.cpp`, `R/`, and `paper/R/fig_schematic.R`.

**Status (2026-12-07, branch `paper/math-and-clarity`):** All items in
sections 1, 2, 3 (items 1–4), 4 (all Figure 1 edits), and 5 (abstract trim
to 236 words, Introduction phrasing and literature-check TODO) have been
applied and verified (`knitr::knit()` clean, zero missing citations or
unreferenced equations). Remaining items awaiting the formal `manica01`
benchmark and author sign-off: replacing `@tbl-prelim` and the dev-history
narrative in `@sec-res-perf` with the formal benchmark tables/figures +
decay-cap ablation, updating `paper/references.bib` release version/DOIs,
and resolving metadata TODOs (co-authors, funding, Zenodo DOIs, reporting
selscan v3 bugs, future directions).

## 1. Mathematics and algorithm (must fix)

1. **Off-by-one step indexing (`@sec-pbwt` vs `@sec-curves` and the code).**
   - `@sec-pbwt` (L326–335) defines steps as **1-based**: $(x_h(k), x_h(k-1), \dots, x_h(1))$.
     Under 1-based steps, a core at step $q$ has only $q - 1$ preceding loci, so
     the largest valid offset on the chromosome is $q - 1$ (and $d_q[u] = 1 \implies \ell_u = q - 1$).
   - `@sec-curves` (L431–433, L443–444) writes $C_k = \sum_{s \le k} g_s$,
     $D(t) = C_q - C_{q-t}$, and detects chromosome ends "by comparing its last
     offset with $q$", all of which assume **0-based** steps $k = 0, \dots, L-1$
     (as in Durbin 2014, `src/ehh_core.cpp`, and `paper/R/fig_schematic.R`).
   - **Edit:** Switch steps in `@sec-pbwt` to **0-based** ($k = 0, \dots, L-1$,
     sequence $(x_h(k), \dots, x_h(0))$, $d_k[i] \in \{0, \dots, k+1\}$,
     $\ell_u = q - d_q[u] \in \{-1, 0, \dots, q\}$), matching the 0-based PBWT
     positions $0, \dots, m-1$ already used in `@sec-curves`. Define $C_0 = 0$
     and $C_k = \sum_{s=1}^{k} \tilde{g}_s$ (distinct from core-relative $g_t$ in
     `@eq-ihh`).

2. **Wrong endpoint in the constant-run trapezoid integral (`@sec-curves`, L445–446).**
   - Currently: *"Over a run of offsets $t_1 < t \le t_2$ in which EHH is
     constant and equal to $H$, the trapezoids of `@eq-ihh` sum to
     $H\,[D(t_2) - D(t_1)]$."*
   - If EHH equals $H$ only on $t_1 < t \le t_2$ (excluding $t_1$), then the
     trapezoid at $t = t_1 + 1$ uses $\mathrm{EHH}(t_1) \neq H$. For the
     trapezoids $t = t_1 + 1, \dots, t_2$ to sum to $H[D(t_2) - D(t_1)]$, EHH
     must be constant and equal to $H$ on **$t_1 \le t \le t_2$** (including
     $t_1$), matching `integrate_curve()` in `src/ehh_core.cpp`.
   - **Edit:** Change `$t_1 < t \le t_2$` to `$t_1 \le t \le t_2$` (and clarify
     that the sum is over the trapezoids $t_1 < t \le t_2$).

3. **Table 1 (`@tbl-stats`, L282) is wrong for unphased nSL and incomplete for unphased iHS.**
   - Combines `unphased iHS, nSL` into one row with *"Curve that stops the
     extension: genotypes 2 and 0 (each separately)"*.
   - Unphased nSL has **no cutoff** (`cutoff = 0` in `src/ehh_results.cpp`),
     just like phased nSL. For unphased iHS, genotypes 2 and 0 each stop at
     their own decay, whereas the two complementary curves (`0 and 1`,
     `1 and 2`) are integrated until *both* homozygous classes have decayed
     (`T_star = max(T_d, T_a)`).
   - **Edit:** Split `unphased iHS` and `unphased nSL` into separate rows, and
     state the stopping rule for both homozygous and complementary curves.

4. **Cutoff stopping offset (`@sec-curves`, L434–436).**
   - Currently: *"the first offset at which it is at or below the cutoff is
     either 1 or the offset of a step."*
   - In `PairCurve::first_decay()`, if $\mathrm{EHH}(0) \le \text{cutoff}$
     (e.g. `cutoff = 1`, or XP/iHH12 with a high cutoff $\ge 0.5$ or $\ge 1/3$),
     the stopping offset is **0** (integral 0, no step taken). Otherwise, since
     $\mathrm{EHH}(0) > \text{cutoff}$ and EHH changes only at steps, the first
     offset $\ge 1$ is always the offset of a step.
   - **Edit:** Change to *"0 if $\mathrm{EHH}(0)$ is already at or below the
     cutoff, or the offset of a step, found by scanning the steps."*

5. **Complexity bounds (`@sec-complexity`, L711–724).**
   - **iHH12 (L721–724):** Currently says *"building the groups adds $O(M + T)$
     per scored core."* Because `ehh12_steps()` uses counting sort only when
     $T \le 8M + 64$ and switches to `std::sort` when $T > 8M + 64$, setup +
     sort + merge is $O(M)$ when $T \le 8M + 64$ and $O(M \log M)$ when
     $T > 8M + 64$ (never $O(T)$ for large $T$). In addition, calling `top2()`
     at each of $S \le \min(M, T + 1)$ distinct step offsets can scan up to
     $O(M/64)$ words per step, giving $O(S M / 64) \subseteq O(M^2 / 64)$
     worst-case per scored core (realised at strong hard sweeps where one large
     haplotype dominates while background singletons merge across distinct
     offsets).
   - **iHS cap retries (L711–716):** State clearly that for exact-bound caps
     (XP, iHH12 stopping curve) there are no retries and per-direction cost is
     strictly $O(L(M + \bar{c}/64))$ (plus a negligible $O(L \log L)$ for the
     `max_extend` binary searches). For iHS, where the cap is a guess multiplied
     by $4c + 64$ on failure, each retry repeats the $O(M)$ edge-selection pass,
     so the worst-case per-core cost is $O(M \log T_{\max} + c_{\text{final}}/64)$,
     even though empirically the average number of attempts is $\approx 1.2$.

6. **Future work: pooled PBWT across multiple populations (Discussion, L1146–1149).**
   - Currently: *"a single pooled PBWT with one prefix count per population
     could give the curves of every population, and every pairwise XP statistic,
     in one sweep."*
   - Single-population iHS/nSL filters loci by each population's *own* MAF, so
     different populations keep different locus sets. A single pooled PBWT over
     all loci gives all $\binom{P}{2}$ pairwise XP statistics (which do not
     filter by MAF) and unfiltered per-population curves (e.g. Rsb or
     `keep_low_freq = TRUE`), not per-population MAF-filtered iHS.
   - **Edit:** Qualify that sentence accordingly.

## 2. Mathematical precision and notation polish

- **Unphased `ciHH` at offset 0 (L265–269):** State explicitly in `@sec-stats`
  that, following selscan, $\mathrm{cEHH}_a(0)$ is set to 1 at the core even
  though $\mathrm{EHH}_S(0) < 1$ when both complementary genotypes are present,
  while for $t \ge 1$ pairs match only if they also share the core genotype.
- **`@eq-ehh12` (L259–263):** Note $n_{(2)} = 0$ if all haplotypes are
  identical; show the simplification $\mathrm{EHH12}(t) = [P(t) + n_{(1)}n_{(2)}]/\binom{M}{2}$,
  which links `@eq-ehh12` directly to `@eq-ehh`, motivates `@sec-ihh12`, and
  explains why $\mathrm{EHH12}(0) = 1$ at any biallelic core.
- **lcp-interval tree remark (L387–391):** Qualify that $[p_u, r_u - 1]$ is a
  maximal identical group for binary (phased) data; for three-allele (unphased)
  data, a three-way split at the same offset produces two adjacent edges of
  equal length whose rectangles partition the three-way pairs into two binary
  splits, leaving `@eq-w` and `@eq-steps` exact.
- **Symbol overloads:**
  - $c$ is used for core locus (L222, L336), offset cap $c$/$\bar{c}$ (L407,
    L465, L707), and population prefix count $c_A[i]$ (L501). Rename the cap
    (e.g. $t_{\text{cap}}$ or $\kappa$) and/or the core locus.
  - $h$ is used both for haplotype index $x_h(j)$ (L221) and for distinct
    haplotype sequences in $\sum_h \binom{n_h}{2}$ (L232, L260).
  - $g_t$ (core-relative, L247) vs $g_s$ (sweep-relative, L432).
- **Completeness details:**
  - Standardisation formula (L271–273): state $(S_j - \mu_b)/\sigma_b$ with
    sample SD ($n_b - 1$), 100 equal-width bins $[k/100, (k+1)/100)$, minimum
    20 scored loci per bin, genome-wide over all scored loci for XP and iHH12.
  - Bidirectional rule & `zero_ihh` (L289–303): state that *both* directions
    must satisfy the stopping rules for a core to be scored, and log-ratio
    statistics require strictly positive summed integrals (`zero_ihh` otherwise).
  - nSL stopping (L297): add *"or at the maximum extension (100 loci by
    default)"* (and note that with `--alt`, $\mathrm{EHH} \ge 1/m > 0$ so nSL
    always runs to `max_extend`).
  - Cap wording (L407, L411, L465, L484, L509, L707): use *"at or below the
    cap"* ($\ell_u + 1 \le c$); write $c = \min(T' + (q - q'), T_{\max})$
    (with $c = T_{\max}$ if $T' = \infty$); clarify that dropping edges above
    the cap while keeping each surviving edge's original position $u$ leaves
    $p_v$, $r_v$, and $w_v$ unchanged.
  - XP block boundaries (L511): *"blocks of the core alleles (or genotypes, for
    unphased data)"*.
  - Exact integer pair counts in `double` (L453): note IEEE-754 `double`
    represents integers exactly up to $2^{53}$ ($> 10^8$ haplotypes).
  - Cross-reference `@eq-ell`, `@eq-w`, `@eq-steps`, and `@eq-wxp` where used.

## 3. Code, validation and benchmark consistency

1. **Outdated phased `gen_tibble` description (L634–640):** Update to reflect
   that phased `gen_tibble`s (`gen_tibble(..., phased = TRUE)`) and direct
   phased VCF import are now in `tidypopgen` (`dev`, PR #228), and remove that
   TODO.
2. **Table 2 (`@tbl-validation`, L850–853, L866, L893):** Row 7 currently prints
   `2,200 / 2,200 identical^a^` while the text and footnote say only 234 of the
   2,200 loci (from the 600-locus fixture) were checked. **Confirmed on
   2026-12-06 via `make test-pipeline` on the full selscan example output
   (`--trunc-ok` off):**
   - unphased iHS vs selscan v3.0.1: **2,200 / 2,200 (100.00%) identical**
     ($r = 1.00000$; selscan v3.0.1 scores 5,372, i.e. 3,172 undefined cores);
   - unphased nSL vs selscan v3.0.1: **46.18% identical** ($r = 0.99802$;
     selscan v3.0.1 scores 5,409 vs tidygensel's 2,181).
   Footnote `^a^` and the TODO at L850–853 can therefore be removed! Also state
   which input format (`.hap`/`.tped` vs `.vcf`) was used for selscan in Table 2,
   and change L848 to *"Every unphased iHS or nSL locus scored by selscan..."*
   (so it does not contradict the 35 pooled-monomorphic XP loci).
3. **Scaling upper bound mismatch:** `paper/tidygensel_mbe.qmd` (L789, L1019)
   says 10,000 to **1,000,000** haplotypes, whereas `paper/benchmark/datasets.tsv`
   stops at **500,000** (`scale_500k`). Make the paper and benchmark match.
4. **Placeholder benchmark tables (L996–1015):** Add `gensel` and `selscan v2.1.1`
   columns (and a table/figure for the 6-tool small-window comparison with
   `rehh` and `hapbin`) to match `@sec-bench-methods`.
5. **BibTeX (`paper/references.bib`):** Update `tidygensel_github` version
   (`0.0.0.9000` -> release version) and resolve the four `TODO` notes
   (L161, L374, L383, L391) at submission.

## 4. Figure 1 (`paper/R/fig_schematic.R`)

1. **Panel reading order (L344):** Layout is currently `A | C` over `B | D`.
   Keep the spatial arrangement (so top-right aligns horizontally with A on
   haplotypes and vertically with D on offset $t$) and **swap the labels B and C**
   (and update text/caption references) so panels read A, B / C, D.
2. **`w=` label position in `panel_pairs` (L253–254):** Move from `(x = u - 1, y = u)`
   (diagonally below-left of corner cell `(u, u - 1)`) to `(x = u, y = u)` (on
   the diagonal, directly below each rectangle's corner cell, matching the
   caption *"shown below its corner"*).
3. **Panel D title vs geometry (L325, L336–337):** `geom_line()` + `geom_area()`
   draws piecewise-linear trapezoid segments rather than a step plot; retitle to
   *"EHH decay and trapezoid integral"* (or note in the subtitle that integer
   offsets are joined linearly to show the trapezoid area).
4. **Panel C/B subtitle (L309):** Change `(u − p) | (r − u)` to
   `(u − p) × (r − u)` to match the `1×3`, `5×1` labels.

## 5. Editorial and structural edits (MBE)

- **Abstract length:** Currently ~295 words; trim to $\le 250$ words for MBE
  (and confirm MBE's section order for Methods/Resources articles).
- **Replace dev-history narrative in `@sec-res-perf` (L929–966, `@tbl-prelim`):**
  Once formal benchmarks are in, replace the chronological "first round / second
  round / commit message" narrative with the formal benchmark tables/figures plus
  a concise **decay-cap ablation** (edges skipped + speedup).
- **Introduction phrasing:**
  - L161: Change *"All the implementations we are aware of, selscan, rehh and
    hapbin..."* to *"Existing implementations, such as selscan [...], rehh [...]
    and hapbin [...], ..."* (avoids reviewer pushback about `scikit-allel`, etc.).
  - L192–193: Replace the literature-check TODO with *"To our knowledge, the
    PBWT has not previously been used to compute EHH-based selection statistics."*
    (verified via literature search on 2026-12-06).
- **Remaining submission TODOs:** co-authors & affiliations (L11, L116),
  funding/compute acknowledgements (L1184), Zenodo DOIs & gensel submodule pin
  (L1165), decision on reporting selscan v3 bugs/differences (L907), final list
  of future directions (L1155).
