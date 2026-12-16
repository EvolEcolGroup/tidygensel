#!/usr/bin/env python3
"""Simulate the example data of tidygensel (example_phased_gt()) with msprime.

Two populations of 50 diploid individuals (pop1 and pop2), which split from
an ancestral population 2,000 generations ago, typed on one chromosome of
4 Mb. In pop1, a new beneficial allele at the centre of the chromosome
(2 Mb) has swept to a frequency of 0.8, with s = 0.05: an incomplete hard
sweep, which iHS, nSL and XP-EHH detect. pop2 is neutral.

msprime simulates sweeps only in a single population, so each population
is simulated alone back to the split (pop1 with the sweep, then the
standard coalescent), and the lineages left at the split are then
simulated together in the ancestral population (msprime's initial_state).
All populations have 10,000 diploid individuals; mutation rate 1.25e-8 and
recombination rate 1e-8 per bp and generation (a uniform map of 1 cM/Mb).
Only sites with a single mutation are kept (biallelic).

Writes <out>.tsv: a header line, then one line per site with its 1-based
position and a string of the alleles of the haplotypes (0 ancestral, 1
derived; the two haplotypes of each individual of pop1, then of pop2); and
<out>.json with the parameters, the versions and the number of sites.
data-raw/example_data.R turns them into inst/extdata/example_phased.rds.

Usage: python3 data-raw/example_data.py <out prefix>
(msprime 1.3.3, tskit 0.5.8: the environment of paper/benchmark/environment.yml)
"""

import json
import sys

import msprime
import numpy as np
import tskit

P = dict(
    n_individuals=50,      # diploid individuals per population
    sequence_length=4_000_000,
    population_size=10_000,
    split_time=2_000,      # generations
    recombination_rate=1e-8,
    mutation_rate=1.25e-8,
    sweep_position=2_000_000,
    sweep_s=0.05,
    sweep_end_frequency=0.8,
    seed=2026,
)


def main(out):
    L = P["sequence_length"]
    N = P["population_size"]
    T = P["split_time"]
    r = P["recombination_rate"]
    sweep = msprime.SweepGenicSelection(
        position=P["sweep_position"], start_frequency=1 / (2 * N),
        end_frequency=P["sweep_end_frequency"], s=P["sweep_s"], dt=1e-6)
    # each population alone back to the split
    ts1 = msprime.sim_ancestry(
        P["n_individuals"], population_size=N, sequence_length=L,
        recombination_rate=r, model=[sweep, msprime.StandardCoalescent()],
        end_time=T, random_seed=P["seed"])
    ts2 = msprime.sim_ancestry(
        P["n_individuals"], population_size=N, sequence_length=L,
        recombination_rate=r, end_time=T, random_seed=P["seed"] + 1)

    # their union (the samples of pop1, then of pop2), all in population 0
    tables = ts1.dump_tables()
    t2 = ts2.tables
    n_nodes = tables.nodes.num_rows
    n_ind = tables.individuals.num_rows
    for ind in t2.individuals:
        tables.individuals.append(ind)
    for node in t2.nodes:
        tables.nodes.append(node.replace(
            individual=node.individual + n_ind if node.individual >= 0 else -1))
    for e in t2.edges:
        tables.edges.add_row(e.left, e.right, e.parent + n_nodes,
                             e.child + n_nodes)
    tables.sort()
    # the lineages left at the split, in the ancestral population
    ts = msprime.sim_ancestry(
        initial_state=tables, population_size=N, recombination_rate=r,
        start_time=T, random_seed=P["seed"] + 2)
    ts = msprime.sim_mutations(
        ts, rate=P["mutation_rate"], model=msprime.BinaryMutationModel(),
        discrete_genome=True, random_seed=P["seed"] + 3)

    # sites with one mutation (biallelic), polymorphic in the sample
    n_hap = 4 * P["n_individuals"]
    samples = ts.samples()
    assert len(samples) == n_hap
    pos, rows = [], []
    for var in ts.variants(samples=samples):
        if len(var.site.mutations) != 1:
            continue
        g = var.genotypes
        if g.min() == g.max():
            continue
        pos.append(int(var.site.position) + 1)
        rows.append("".join("1" if a else "0" for a in g))
    with open(out + ".tsv", "w") as f:
        f.write("position\talleles\n")
        for p, s in zip(pos, rows):
            f.write(f"{p}\t{s}\n")
    info = dict(P, n_sites=len(pos), msprime=msprime.__version__,
                tskit=tskit.__version__, numpy=np.__version__)
    with open(out + ".json", "w") as f:
        json.dump(info, f, indent=1)
    print(f"{len(pos)} sites", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1])
