# Helpers shared by the benchmark scripts: logging, the dataset registry, and
# the timing / peak memory wrapper.
#
# shellcheck shell=bash

set -o pipefail

msg() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

need() {
  command -v "$1" > /dev/null 2>&1 && return 0
  if [ "${DRY_RUN:-0}" = 1 ]; then
    msg "WARNING: $1 not found in PATH (dry run, continuing)"
    return 0
  fi
  die "$1 not found in PATH (see environment.yml)"
}

# run a command, honouring DRY_RUN
run() {
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: %s\n' "$*" >&2
  else
    "$@"
  fi
}

mkdirs() { mkdir -p "$RAW_DIR" "$FILT_DIR" "$SIM_DIR" "$GT_DIR" "$RES_DIR" "$LOG_DIR" "$BENCH_WORK/bin"; }

# --------------------------------------------------------------- the registry
# Print the fields of the datasets of the current profile (or of $DATASETS).
# Usage: dataset_rows            -> one tab separated row per dataset
#        dataset_field <name> <column>
dataset_rows() {
  awk -F'\t' -v prof="${PROFILE:-ws}" -v want="${DATASETS:-}" '
    /^#/ || /^name\t/ || NF < 8 { next }
    {
      if (want != "") {
        found = 0
        n = split(want, a, /[ ,]+/)
        for (i = 1; i <= n; i++) if (a[i] == $1) found = 1
        if (!found) next
      } else if (prof == "full") {
        if ($7 == "test") next # "full" is ws + full, never the test data
      } else if ($7 != prof) {
        next
      }
      print
    }' "$BENCH_DIR/datasets.tsv"
}

dataset_field() {
  awk -F'\t' -v name="$1" -v col="$2" '
    /^#/ { next }
    $1 == name { print $col }' "$BENCH_DIR/datasets.tsv"
}

dataset_names() { dataset_rows | cut -f1; }

# Does this dataset run statistic $2?
dataset_has_stat() {
  case ",$(dataset_field "$1" 6)," in *",$2,"*) return 0 ;; *) return 1 ;; esac
}

# ------------------------------------------------------ tools and their grids
# Which (statistic, phasing) each tool implements (plan.md section 4).
#   selscan, tidygensel, gensel: everything (iHH12 is phased only)
#   rehh:   iHS and XP-EHH, phased and unphased (its own unphased EHH, which
#           is not selscan's multilocus-genotype definition); no nSL, iHH12
#   hapbin: iHS and XP-EHH, phased only
tool_supports() { # tool_supports <tool> <stat> <phasing>
  case $1 in
    selscan21 | selscan3 | selscan32 | selscan3_thap | selscan203 | tidygensel | gensel)
      if [ "$2" = ihh12 ] && [ "$3" = unphased ]; then return 1; fi
      return 0
      ;;
    rehh)
      case "$2.$3" in ihs.phased | ihs.unphased | xpehh.phased | xpehh.unphased) return 0 ;; esac
      return 1
      ;;
    hapbin)
      case "$2.$3" in ihs.phased | xpehh.phased) return 0 ;; esac
      return 1
      ;;
  esac
  return 1
}

# The largest thread count of THREADS (the paper's "16").
max_threads() { printf '%s\n' $THREADS | sort -n | tail -1; }

# Repeats of a tool (REPS_<tool>, or REPS), or at a thread count when
# REPS_T<threads> is set (config.sh).
# reps_of <tool> [threads]
reps_of() {
  local v="REPS_$1" t="REPS_T${2:-none}"
  printf '%s' "${!t:-${!v:-$REPS}}"
}

# The cells a tool runs, one per line: dataset<TAB>stat<TAB>phasing<TAB>threads
# restricted to the datasets of the profile (or DATASETS), to STATS and
# PHASINGS, and to what the tool implements. GRID_<tool> is a "+"-separated
# union of
#   full   the full factorial: datasets.tsv statistics x PHASINGS x THREADS
#   paper  the cells of the selscan 2.1 paper (paper_grid.tsv) that the
#          paper ran this tool in (selscan v3.0.1 and gensel: those of v2.1)
#   max    the full factorial at the largest thread count only
#   small  the full factorial on the datasets of SMALL_DATASETS only (the
#          all-tools comparison)
# e.g. "paper+max+small" (selscan v3.0.1) or "small" (rehh, hapbin).
# GRID_THREADS (unset by default), e.g. "1": keep only the cells at these
# thread counts (selscan's single-threaded cells, with THREADS="1 8").
grid_cells() {
  local tool=$1 mode_var="GRID_$1"
  local mode=${!mode_var:-full}
  local names small parts part
  names=" $(dataset_names | tr '\n' ' ') "
  small=" ${SMALL_DATASETS:-} "
  parts=" ${mode//+/ } "
  for part in $parts; do
    case $part in full | paper | max | small) ;;
      *) die "unknown grid mode '$part' in GRID_$tool=$mode" ;;
    esac
  done
  local paper_tool=$tool
  case $tool in selscan3 | selscan32 | selscan203 | gensel) paper_tool=selscan21 ;; esac
  {
    case $parts in *" paper "*)
      awk -F'\t' -v tool="$paper_tool" -v max="$(max_threads)" -v all="${REHH_ALL_CELLS:-0}" '
        /^#/ || /^table\t/ || NF < 6 { next }
        {
          ok = index("," $6 ",", "," tool ",") > 0
          # rehh where the paper says it did not finish: only on request
          if (!ok && tool == "rehh" && all == 1 && $7 == 1) ok = 1
          if (!ok) next
          th = ($5 == "max") ? max : $5
          print $2 "\t" $3 "\t" $4 "\t" th
        }' "$BENCH_DIR/paper_grid.tsv"
      ;;
    esac
    local name stat phasing th threads
    for part in $parts; do
      case $part in
        full | small) threads=$THREADS ;;
        max) threads=$(max_threads) ;;
        *) continue ;;
      esac
      for name in $names; do
        if [ "$part" = small ]; then
          case $small in *" $name "*) ;; *) continue ;; esac
        fi
        for stat in $STATS; do
          dataset_has_stat "$name" "$stat" || continue
          for phasing in $PHASINGS; do
            for th in $threads; do
              printf '%s\t%s\t%s\t%s\n' "$name" "$stat" "$phasing" "$th"
            done
          done
        done
      done
    done
  } | awk -F'\t' -v names="$names" -v stats=" $STATS " -v phasings=" $PHASINGS " '
      index(names, " " $1 " ") && index(stats, " " $2 " ") &&
        index(phasings, " " $3 " ") && !seen[$0]++' |
    while IFS=$'\t' read -r name stat phasing th; do
      if [ -n "${GRID_THREADS:-}" ]; then
        case " $GRID_THREADS " in *" $th "*) ;; *) continue ;; esac
      fi
      if tool_supports "$tool" "$stat" "$phasing"; then
        printf '%s\t%s\t%s\t%s\n' "$name" "$stat" "$phasing" "$th"
      fi
    done
  return 0
}

# The tag of a run, shared by every tool's output files and by the
# comparison: <dataset>.<stat>.<phasing>.tr<0|1>.t<threads>
run_tag() { printf '%s.%s.%s.tr%s.t%s' "$1" "$2" "$3" "$4" "$5"; }

# Where a tool's outputs go (the first repeat of each cell is kept; later
# repeats write to scratch.<tag> and overwrite each other).
out_dir_of() { printf '%s/out/%s' "$RES_DIR" "$1"; }

# Version string of a tool, for the tables.
tool_version() {
  case $1 in
    selscan21) printf '%s' "${SELSCAN21_TAG#v}" ;;
    selscan3 | selscan3_thap) printf '%s' "$SELSCAN3_VERSION" ;;
    selscan32) printf '%s' "$SELSCAN32_VERSION" ;;
    selscan203) printf '2.0.3' ;;
    hapbin) printf '%s' "${HAPBIN_TAG#v}" ;;
    gensel) # "gensel 0.1.0 (tidygensel core e39ae17)" -> 0.1.0+core.e39ae17
      "$GENSEL" --version 2> /dev/null |
        awk 'NR == 1 { c = $NF; sub(/\)$/, "", c); printf "%s+core.%s", $2, c }' ||
        printf 'NA'
      ;;
    *) printf 'NA' ;;
  esac
}

# The status of a finished run from its exit code (under `timeout`).
run_status() {
  case $1 in
    0) printf 'ok' ;;
    124) printf 'timeout' ;;
    137) printf 'killed' ;; # SIGKILL: usually the out of memory killer
    *) printf 'failed:%s' "$1" ;;
  esac
}

# The header of timings.tsv (one row per run, every tool).
TIMINGS_HEADER=$'role\ttool\tversion\tdataset\tstat\tphasing\tthreads\trep\tmap\ttrunc_ok\tstatus\twall_s\tanon_kb\tmaxrss_kb\tfile_kb\tcpu_pct\tload_s\tinner_s\tn_scored\tout'

# Has (role, tool, dataset, stat, phasing, threads, rep, trunc_ok) already
# finished with status "ok" in timings.tsv? Lets interrupted runs resume
# without repeating finished multi-hour cells.
already_timed() { # already_timed <role> <tool> <dataset> <stat> <phasing> <threads> <rep> <trunc>
  local f="$RES_DIR/timings.tsv"
  [ -s "$f" ] || return 1
  awk -F'\t' -v r="$1" -v t="$2" -v d="$3" -v s="$4" -v p="$5" -v th="$6" -v rep="$7" -v tr="$8" \
    'NR > 1 && $1 == r && $2 == t && $4 == d && $5 == s && $6 == p && $7 == th && $8 == rep && $10 == tr && $11 == "ok" { found = 1; exit }
     END { exit !found }' "$f"
}

# ------------------------------------------------------------ file name rules
# The filtered VCF of a dataset (for XP datasets, $2 is the population).
vcf_of() {
  local name=$1 pop=${2:-}
  if [ -n "$pop" ]; then
    printf '%s/%s.%s.vcf.gz' "$FILT_DIR" "$name" "$pop"
  else
    printf '%s/%s.vcf.gz' "$FILT_DIR" "$name"
  fi
}
# The selscan map file (one line per site of the filtered VCF).
map_of() { printf '%s/%s.map' "$FILT_DIR" "$1"; }
# The gen_tibble of a dataset.
gt_of() { printf '%s/%s.gt' "$GT_DIR" "$1"; }

# The input the timed selscan run reads: the plain VCF if DECOMPRESS_VCF=1 and
# it exists, the bgzipped one otherwise.
vcf_input() {
  local f plain
  f=$(vcf_of "$@")
  plain=${f%.gz}
  if [ "${DECOMPRESS_VCF:-0}" = 1 ] && [ -s "$plain" ]; then printf '%s' "$plain"
  else printf '%s' "$f"; fi
}

# ------------------------------------------------- timing and peak memory
# run_timed <tag> <timefile> -- <command...>
#
# Runs the command under `/usr/bin/time -v` (authoritative wall clock and peak
# RSS) with `nice`, and in parallel samples the resident memory of the whole
# process tree, splitting it into anonymous and file backed pages. The split
# matters here: tidygensel reads the genotypes from a memory mapped backing
# file, so its peak RSS includes evictable page cache, which overstates the
# memory it actually needs; RssAnon is the part that cannot be evicted.
# selscan holds its data in anonymous memory, so for it the two agree.
#
# Writes `/usr/bin/time -v` output to <timefile>, a one line memory summary to
# <timefile>.mem (maxrss_kb anon_kb file_kb samples), and everything the
# command printed to <timefile>.out (selscan writes a progress bar to its
# standard output, and the R workers write the line the driver reads).
#
# The command is stopped after TIME_LIMIT_S seconds (`timeout`, 48 hours by
# default, as in the paper), and then returns 124; run_status() turns the
# exit code into the status column of timings.tsv.
# Returns the exit status of the command.
run_timed() {
  local tag=$1 timefile=$2
  shift 2
  [ "$1" = "--" ] && shift
  local memfile="$timefile.mem"
  mkdir -p "$(dirname "$timefile")"
  local -a cap=()
  if [ "${TIME_LIMIT_S:-0}" -gt 0 ] 2> /dev/null; then
    cap=(timeout --kill-after=300 "$TIME_LIMIT_S")
  fi
  local -a pin=()
  local -a omp_env=()
  if [[ "$tag" =~ \.t([0-9]+)$ ]]; then
    local th="${BASH_REMATCH[1]}"
    local var="PIN_CPUS_${th}"
    local cpus="${!var:-}"
    if [ -n "$cpus" ] && command -v taskset > /dev/null 2>&1; then
      pin=(taskset -c "$cpus")
    fi
    if [ -n "${PIN_OMP_BIND:-}" ]; then
      omp_env=(env "OMP_PROC_BIND=${PIN_OMP_BIND}" OMP_PLACES=cores)
    fi
  fi
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: [%s] /usr/bin/time -v -o %s nice -n %s %s %s %s %s\n' \
      "$tag" "$timefile" "${NICE:-19}" "${pin[*]}" "${omp_env[*]}" "${cap[*]}" "$*" >&2
    return 0
  fi
  /usr/bin/time -v -o "$timefile" nice -n "${NICE:-19}" "${pin[@]}" "${omp_env[@]}" "${cap[@]}" "$@" \
    > "$timefile.out" 2>&1 &
  local root=$!
  mem_sample "$root" "$memfile" &
  local sampler=$!
  local status=0
  wait "$root" || status=$?
  wait "$sampler" 2>/dev/null || true
  return "$status"
}

# Sample the resident memory of a process tree until it exits.
# mem_sample <root pid> <output file>
mem_sample() {
  local root=$1 out=$2 interval=${MEM_INTERVAL:-0.2}
  local max_rss=0 max_anon=0 max_file=0 n=0
  while kill -0 "$root" 2> /dev/null; do
    local line
    line=$(mem_tree "$root") || line="0 0 0"
    local rss anon file
    read -r rss anon file <<< "$line"
    [ "${rss:-0}" -gt "$max_rss" ] && max_rss=$rss
    [ "${anon:-0}" -gt "$max_anon" ] && max_anon=$anon
    [ "${file:-0}" -gt "$max_file" ] && max_file=$file
    n=$((n + 1))
    sleep "$interval"
  done
  printf '%s %s %s %s\n' "$max_rss" "$max_anon" "$max_file" "$n" > "$out"
}

# Print a process and all its descendants, one pid per line. Uses
# /proc/<pid>/task/<tid>/children (cheap, no forks); if the kernel does not
# provide it, falls back to one scan of /proc.
descendants() {
  local root=$1
  if [ -r "/proc/$root/task/$root/children" ]; then
    local queue=("$root") pid kids
    while [ ${#queue[@]} -gt 0 ]; do
      pid=${queue[0]}
      queue=("${queue[@]:1}")
      printf '%s\n' "$pid"
      kids=""
      local c k
      for c in "/proc/$pid/task/"*"/children"; do
        [ -r "$c" ] || continue
        # the children file has no trailing newline, so `read` returns 1
        # although it did read the pids: ignore its status
        k=""
        read -r k < "$c" 2> /dev/null
        kids="$kids $k"
      done
      # shellcheck disable=SC2086
      set -- $kids
      [ $# -gt 0 ] && queue+=("$@")
    done
    return
  fi
  # fallback: ppid of every process, then the transitive closure
  local p line rest
  local -a pids=() ppids=()
  for p in /proc/[0-9]*/stat; do
    read -r line < "$p" 2> /dev/null || continue
    rest=${line#*") "} # drop "<pid> (<comm>) "
    pids+=("${line%% *}")
    # shellcheck disable=SC2086
    set -- $rest # $1 = state, $2 = ppid
    ppids+=("$2")
  done
  local -A keep=() parent=()
  local i
  for i in "${!pids[@]}"; do parent[${pids[$i]}]=${ppids[$i]}; done
  keep[$root]=1
  local pass pid
  for pass in 1 2 3 4 5 6 7 8; do
    for pid in "${pids[@]}"; do
      [ -n "${keep[${parent[$pid]:-0}]:-}" ] && keep[$pid]=1
    done
  done
  for pid in "${!keep[@]}"; do printf '%s\n' "$pid"; done
}

# Sum VmRSS / RssAnon / RssFile (kB) over a process and its descendants.
mem_tree() {
  local root=$1 pid key val rss=0 anon=0 file=0
  while read -r pid; do
    [ -r "/proc/$pid/status" ] || continue
    # a process can exit between the test above and the read below, and then
    # the read fails with "No such process"; that sample is simply lost, so
    # keep the noise out of the log rather than out of the measurement
    {
      while read -r key val _; do
        case $key in
          VmRSS:) rss=$((rss + val)) ;;
          RssAnon:) anon=$((anon + val)) ;;
          RssFile:) file=$((file + val)) ;;
        esac
      done < "/proc/$pid/status"
    } 2> /dev/null
  done < <(descendants "$root")
  printf '%s %s %s\n' "$rss" "$anon" "$file"
}

# Parse `/usr/bin/time -v` output: prints "wall_seconds maxrss_kb cpu_percent"
parse_time() {
  # the label of the wall clock line itself contains colons
  # ("Elapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03"), so the value is
  # what follows the last "): "
  awk '
    /Elapsed \(wall clock\) time/ {
      v = $0
      sub(/^.*\): */, "", v)
      n = split(v, t, ":")
      if (n == 3) wall = t[1] * 3600 + t[2] * 60 + t[3]
      else if (n == 2) wall = t[1] * 60 + t[2]
      else wall = t[1]
    }
    /Maximum resident set size/ { rss = $NF }
    /Percent of CPU this job got/ { cpu = $NF; sub(/%/, "", cpu) }
    END { printf "%s %s %s\n", wall + 0, rss + 0, cpu + 0 }' "$1" 2> /dev/null ||
    echo "0 0 0"
}

# selscan writes "Input file loaded in X s." and "Program took Y seconds" to
# its .log; prints "load_seconds total_seconds" (0 if absent).
parse_selscan_log() {
  awk '
    /Input file loaded in/ { for (i = 1; i <= NF; i++) if ($i == "in") load = $(i + 1) }
    /Program took/ { for (i = 1; i <= NF; i++) if ($i == "took") total = $(i + 1) }
    END { printf "%s %s\n", load + 0, total + 0 }' "$1" 2> /dev/null
}

# gensel prints, for each chromosome, "[gensel] chromosome <c>: ... (<s> s)"
# with the time of the scan of that chromosome alone (after it has been read
# from the VCF), and its log ends with "finished: <date> (<total> s)".
# Prints "load_seconds scan_seconds": the scan is the sum over chromosomes,
# and "load" is the rest (parsing the VCF, standardising, writing).
# parse_gensel <captured output> <log>
parse_gensel() {
  local scan total
  scan=$(awk '/^\[gensel\] chromosome / {
      v = $NF; s = $(NF - 1); sub(/^\(/, "", s); if (v == "s)") t += s
    } END { printf "%.3f", t + 0 }' "$1" 2> /dev/null)
  total=$(awk '/^finished: / { v = $(NF - 1); sub(/^\(/, "", v); t = v } END { print t + 0 }' \
    "$2" 2> /dev/null)
  awk -v t="${total:-0}" -v s="${scan:-0}" 'BEGIN { l = t - s; if (l < 0) l = 0; printf "%.3f %.3f\n", l, s }'
}

# Record one run in $RES_DIR/timings.tsv from its time and memory files.
# record_run <role> <tool> <dataset> <stat> <phasing> <threads> <rep>
#            <trunc_ok> <exit code> <timefile> <load_s> <inner_s> <n_scored> <out>
record_run() {
  local role=$1 tool=$2 name=$3 stat=$4 phasing=$5 th=$6 rep=$7 trunc=$8
  local code=$9 timefile=${10} load=${11} inner=${12} n=${13} out=${14}
  local wall rss cpu rss_s anon file nsamp
  read -r wall rss cpu < <(parse_time "$timefile")
  read -r rss_s anon file nsamp < <(cat "$timefile.mem" 2> /dev/null || echo "0 0 0 0")
  record "$RES_DIR/timings.tsv" "$TIMINGS_HEADER" "$role" "$tool" \
    "$(tool_version "$tool")" "$name" "$stat" "$phasing" "$th" "$rep" \
    "$MAP_MODE" "$trunc" "$(run_status "$code")" "$wall" "$anon" "$rss" \
    "$file" "$cpu" "$load" "$inner" "$n" "$out"
}

# Append a row to a results TSV, writing the header first if the file is new.
record() {
  local file=$1 header=$2
  shift 2
  mkdir -p "$(dirname "$file")"
  if [ ! -s "$file" ]; then printf '%s\n' "$header" > "$file"; fi
  printf '%s\n' "$(printf '%s\t' "$@" | sed 's/\t$//')" >> "$file"
}
