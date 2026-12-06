#!/usr/bin/env python3
"""04 - msprime simulations of the benchmark (paper section 2.5, Tables 1, 6).

Three recipes:

  neutral  a neutral coalescent, mutation and recombination rates 1e-8.
           The paper's Table 1 row is 5,000 individuals (10,000 haplotypes),
           "1 B" sites and 1.2 M sites with MAF >= 0.05. 1e9 is the *sequence
           length* in bp, not a number of variants: with Ne = 10,000 and
           mu = 1e-8, a 1 Gb sequence segregates ~3.9 M sites in 10,000
           haplotypes, of which ~30 % have MAF >= 0.05, i.e. ~1.2 M, which is
           exactly what Table 1 reports. See plan.md, open question Q3.
           Simulated in independent chunks (--chunk) that are concatenated
           into one "chromosome": one 1 Gb ancestry simulation needs far more
           memory and time than the benchmark needs to spend, and each chunk
           has the same LD structure. The chunk boundaries behave like
           perfectly unlinked positions, which only affects a handful of
           cores per boundary (they are skipped or truncated).

  sweep    the paper's sweep: L = 10 Mb, Ne = 5,000, mu = 1e-7, r = 1e-9,
           beneficial allele at L/2 going from 0.1 to 0.9, s = 0.25,
           dt = 1e-6, 10,000 individuals.

  scale    the neutral recipe at 10K, 50K, 100K, 500K (and 1M) haplotypes for
           Table 6 / Figure 3. The paper reports 11-12 K sites with
           MAF >= 0.05 for these, which 1 Gb cannot give; --length defaults
           to 10 Mb, which lands in that range. See plan.md, open question Q4.

For each dataset <name> this writes, into --out-dir:
  <name>.raw.vcf.gz   the simulated genotypes, before filtering
  <name>.vcf.gz       filtered exactly as 02_filter.sh filters the real data
                      (biallelic SNPs, no missing data, all phased, no
                      duplicated positions, polymorphic), IDs "1_<pos>"
  <name>.sites.tsv    chrom, pos, id of every site of the filtered VCF
  <name>.map          selscan map file. The recombination rate is constant,
                      so the genetic position is 100 * r * pos cM.
  <name>.stats.json   the numbers for Table 1

Usage:
  python3 04_simulate.py neutral --out-dir DIR
  python3 04_simulate.py sweep   --out-dir DIR
  python3 04_simulate.py scale   --out-dir DIR --haplotypes 50000
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile


def log(msg):
    print(f"[04_simulate] {msg}", file=sys.stderr, flush=True)


def run(cmd, **kwargs):
    log(" ".join(str(c) for c in cmd))
    return subprocess.run(cmd, check=True, **kwargs)


def simulate_chunks(args, msprime):
    """Yield (tree sequence, position offset) for each piece of the dataset."""
    length = int(args.length)
    if args.recipe == "sweep":
        chunks = [(length, 0)]
    else:
        chunk = int(args.chunk) if args.chunk else length
        chunks = []
        start = 0
        while start < length:
            chunks.append((min(chunk, length - start), start))
            start += chunk
    for i, (this, offset) in enumerate(chunks):
        if args.recipe == "sweep":
            model = [
                msprime.SweepGenicSelection(
                    position=this / 2,
                    start_frequency=args.start_frequency,
                    end_frequency=args.end_frequency,
                    s=args.s,
                    dt=args.dt,
                ),
                msprime.StandardCoalescent(),
            ]
            log(f"sweep: {this / 1e6:.1f} Mb, Ne = {args.ne:g}, s = {args.s}, "
                f"{args.start_frequency} -> {args.end_frequency}, "
                f"{args.samples} individuals")
        else:
            model = None
            log(f"neutral piece {i + 1}/{len(chunks)}: {this / 1e6:.1f} Mb at "
                f"offset {offset / 1e6:.1f} Mb, {args.samples} individuals")
        kwargs = dict(
            samples=args.samples,
            sequence_length=this,
            recombination_rate=args.recombination_rate,
            population_size=args.ne,
            ploidy=2,
            random_seed=args.seed + i,
        )
        if model is not None:
            kwargs["model"] = model
        ts = msprime.sim_ancestry(**kwargs)
        ts = msprime.sim_mutations(
            ts, rate=args.mutation_rate, random_seed=args.seed + 10007 + i
        )
        log(f"  {ts.num_sites} sites, {ts.num_trees} trees")
        yield ts, offset


class _VcfStream:
    """Stream ts.write_vcf() straight into bgzip without an uncompressed file."""

    def __init__(self, sink, total_length, keep_header):
        self.sink = sink
        self.total_length = total_length
        self.keep_header = keep_header
        self.in_header = True
        self.buf = ""

    def write(self, data):
        if not self.in_header:
            self.sink.write(data.encode("ascii"))
            return len(data)
        self.buf += data
        while "\n" in self.buf:
            line, self.buf = self.buf.split("\n", 1)
            if line.startswith("#"):
                if self.keep_header:
                    if line.startswith("##contig="):
                        line = "##contig=<ID=1,length=%d>" % self.total_length
                    self.sink.write((line + "\n").encode("ascii"))
            else:
                self.in_header = False
                self.sink.write((line + "\n").encode("ascii"))
                if self.buf:
                    self.sink.write(self.buf.encode("ascii"))
                    self.buf = ""
                break
        return len(data)

    def flush(self):
        if self.buf:
            if not self.in_header or self.keep_header:
                self.sink.write(self.buf.encode("ascii"))
            self.buf = ""


def write_raw_vcf(args, msprime, path):
    """Write all the pieces into one bgzipped VCF, offsetting the positions."""
    import numpy as np

    total = int(args.length)
    with open(path, "wb") as out_fh, subprocess.Popen(
        ["bgzip", "-c", "-@", str(args.io_threads)],
        stdin=subprocess.PIPE,
        stdout=out_fh,
    ) as bgz:
        first = True
        for ts, offset in simulate_chunks(args, msprime):
            stream = _VcfStream(bgz.stdin, total, keep_header=first)
            ts.write_vcf(
                stream,
                contig_id="1",
                # integer positions, strictly positive, offset into
                # the concatenated "chromosome"
                position_transform=lambda p: np.maximum(
                    1, np.round(p).astype(np.int64) + offset
                ),
            )
            stream.flush()
            first = False
            del ts
        bgz.stdin.close()
        if bgz.wait() != 0:
            raise RuntimeError("bgzip failed")


def filter_vcf(raw, out, io_threads=2):
    """The filter of 02_filter.sh, applied to the simulated VCF.

    Biallelic SNPs, no missing genotypes, all genotypes phased, no duplicated
    positions, polymorphic; AC/AN/AF recomputed; ID set to <chrom>_<pos>.
    """
    # `-c 1:minor` comes after +fill-tags: it reads INFO/AC
    cmd = (
        f"bcftools view --threads {io_threads} -m2 -M2 -v snps -g ^miss -p "
        f"-Ou {raw} "
        f"| bcftools norm --rm-dup snps -Ou - "
        f"| bcftools +fill-tags -Ou - -- -t AC,AN,AF "
        f"| bcftools view --threads {io_threads} -c 1:minor -Ou - "
        f"| bcftools annotate --set-id '%CHROM\\_%POS' --threads {io_threads} "
        f"-Oz -o {out} -"
    )
    log(cmd)
    subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)
    run(["bcftools", "index", "-f", "--csi", out])


def write_map_and_sites(out_vcf, name, out_dir, args):
    """selscan map file and site list, from the filtered VCF."""
    sites = os.path.join(out_dir, f"{name}.sites.tsv")
    mapf = os.path.join(out_dir, f"{name}.map")
    with open(sites, "w") as fs:
        subprocess.run(
            ["bcftools", "query", "-f", "%CHROM\t%POS\t%ID\n", out_vcf],
            check=True, stdout=fs,
        )
    cm_per_bp = 100.0 * args.recombination_rate
    n = 0
    n_maf = 0
    with open(sites) as fs, open(mapf, "w") as fm:
        for line in fs:
            chrom, pos, locus = line.rstrip("\n").split("\t")
            fm.write("%s %s %.10f %s\n" % (chrom, locus, cm_per_bp * int(pos), pos))
            n += 1
    out = subprocess.run(
        ["bcftools", "view", "-H", "-q", f"{args.maf}:minor", out_vcf],
        check=True, stdout=subprocess.PIPE,
    )
    n_maf = out.stdout.count(b"\n")
    return n, n_maf


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("recipe", choices=["neutral", "sweep", "scale"])
    p.add_argument("--out-dir", required=True,
                   help="where the filtered VCF, map and sites go ($FILT_DIR)")
    p.add_argument("--raw-dir", default=None,
                   help="where the unfiltered VCF goes ($SIM_DIR); "
                        "defaults to --out-dir")
    p.add_argument("--name", default=None, help="output basename")
    p.add_argument("--samples", type=int, default=None, help="individuals")
    p.add_argument("--haplotypes", type=int, default=None,
                   help="haplotypes; overrides --samples")
    p.add_argument("--length", type=float, default=None)
    p.add_argument("--chunk", type=float, default=None,
                   help="simulate the neutral recipes in pieces of this length")
    p.add_argument("--ne", type=float, default=None)
    p.add_argument("--mutation-rate", type=float, default=None)
    p.add_argument("--recombination-rate", type=float, default=None)
    p.add_argument("--s", type=float, default=0.25)
    p.add_argument("--start-frequency", type=float, default=0.1)
    p.add_argument("--end-frequency", type=float, default=0.9)
    p.add_argument("--dt", type=float, default=1e-6)
    p.add_argument("--maf", type=float, default=0.05)
    p.add_argument("--seed", type=int, default=20251103)
    p.add_argument("--io-threads", type=int, default=2)
    p.add_argument("--keep-raw", action="store_true",
                   help="keep <name>.raw.vcf.gz (it can be very large)")
    args = p.parse_args()

    if args.recipe == "sweep":
        args.samples = args.samples or 10000
        args.length = args.length or 10e6
        args.ne = args.ne or 5000
        args.mutation_rate = args.mutation_rate or 1e-7
        args.recombination_rate = args.recombination_rate or 1e-9
    else:
        args.samples = args.samples or 5000
        args.length = args.length or (1e9 if args.recipe == "neutral" else 10e6)
        args.ne = args.ne or 10000
        args.mutation_rate = args.mutation_rate or 1e-8
        args.recombination_rate = args.recombination_rate or 1e-8
        if args.recipe == "neutral" and args.chunk is None:
            args.chunk = 100e6
    if args.haplotypes:
        args.samples = args.haplotypes // 2
    name = args.name or (
        args.recipe if args.recipe != "scale"
        else "scale_%dk" % (args.samples * 2 // 1000)
    )
    raw_dir = args.raw_dir or args.out_dir
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(raw_dir, exist_ok=True)

    import msprime  # late, so that --help works without it

    log(f"msprime {msprime.__version__}; dataset {name}")
    raw = os.path.join(raw_dir, f"{name}.raw.vcf.gz")
    out = os.path.join(args.out_dir, f"{name}.vcf.gz")
    if not os.path.exists(raw):
        write_raw_vcf(args, msprime, raw)
    else:
        log(f"{raw} exists, not simulating again")
    filter_vcf(raw, out, args.io_threads)
    n_sites, n_maf = write_map_and_sites(out, name, args.out_dir, args)
    stats = {
        "name": name,
        "recipe": args.recipe,
        "n_individuals": args.samples,
        "n_haplotypes": args.samples * 2,
        "sequence_length": int(args.length),
        "n_sites": n_sites,
        "n_sites_maf": n_maf,
        "maf": args.maf,
        "mutation_rate": args.mutation_rate,
        "recombination_rate": args.recombination_rate,
        "ne": args.ne,
        "seed": args.seed,
        "msprime": msprime.__version__,
    }
    with open(os.path.join(args.out_dir, f"{name}.stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    # the same summary row that 02_filter.sh records for the real data
    summary = os.path.join(args.out_dir, "sites.tsv")
    if not os.path.exists(summary) or os.path.getsize(summary) == 0:
        with open(summary, "w") as f:
            f.write("dataset\tn_indiv\tn_hap\tn_sites\tn_sites_maf\tvcf\n")
    with open(summary, "a") as f:
        f.write("%s\t%d\t%d\t%d\t%d\t%s\n" % (
            name, args.samples, args.samples * 2, n_sites, n_maf, out))
    if not args.keep_raw:
        os.remove(raw)
    log(f"{name}: {args.samples} individuals, {args.samples * 2} haplotypes, "
        f"{n_sites} sites ({n_maf} with MAF >= {args.maf})")


if __name__ == "__main__":
    main()
