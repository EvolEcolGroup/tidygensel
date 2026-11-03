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

mkdirs() { mkdir -p "$RAW_DIR" "$FILT_DIR" "$SIM_DIR" "$GT_DIR" "$RES_DIR" "$LOG_DIR" "$(dirname "$SELSCAN")"; }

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
      } else if (prof != "full" && $7 != prof) {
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
# Returns the exit status of the command.
run_timed() {
  local tag=$1 timefile=$2
  shift 2
  [ "$1" = "--" ] && shift
  local memfile="$timefile.mem"
  mkdir -p "$(dirname "$timefile")"
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: [%s] /usr/bin/time -v -o %s nice -n %s %s\n' \
      "$tag" "$timefile" "${NICE:-19}" "$*" >&2
    return 0
  fi
  /usr/bin/time -v -o "$timefile" nice -n "${NICE:-19}" "$@" \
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
    while read -r key val _; do
      case $key in
        VmRSS:) rss=$((rss + val)) ;;
        RssAnon:) anon=$((anon + val)) ;;
        RssFile:) file=$((file + val)) ;;
      esac
    done < "/proc/$pid/status"
  done < <(descendants "$root")
  printf '%s %s %s\n' "$rss" "$anon" "$file"
}

# Parse `/usr/bin/time -v` output: prints "wall_seconds maxrss_kb cpu_percent"
parse_time() {
  awk -F': *' '
    /Elapsed \(wall clock\) time/ {
      n = split($NF, t, ":")
      if (n == 3) wall = t[1] * 3600 + t[2] * 60 + t[3]
      else if (n == 2) wall = t[1] * 60 + t[2]
      else wall = t[1]
    }
    /Maximum resident set size/ { rss = $NF }
    /Percent of CPU this job got/ { cpu = $NF; sub(/%/, "", cpu) }
    END { printf "%s %s %s\n", wall + 0, rss + 0, cpu + 0 }' "$1"
}

# selscan writes "Input file loaded in X s." and "Program took Y seconds" to
# its .log; prints "load_seconds total_seconds" (0 if absent).
parse_selscan_log() {
  awk '
    /Input file loaded in/ { for (i = 1; i <= NF; i++) if ($i == "in") load = $(i + 1) }
    /Program took/ { for (i = 1; i <= NF; i++) if ($i == "took") total = $(i + 1) }
    END { printf "%s %s\n", load + 0, total + 0 }' "$1" 2> /dev/null
}

# Append a row to a results TSV, writing the header first if the file is new.
record() {
  local file=$1 header=$2
  shift 2
  mkdir -p "$(dirname "$file")"
  if [ ! -s "$file" ]; then printf '%s\n' "$header" > "$file"; fi
  printf '%s\n' "$(printf '%s\t' "$@" | sed 's/\t$//')" >> "$file"
}
