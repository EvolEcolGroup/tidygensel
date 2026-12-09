"""Simulate the benchmark's scale recipe and write a raw genotype matrix.

Usage: sim.py <haplotypes> <out prefix>
Writes <prefix>.bin (individuals x loci, column-major bytes: 0 = 0|0,
1 = 0|1, 2 = 1|1, 4 = 1|0) and <prefix>.pos (one position in bp per line).
"""
import sys
import numpy as np
import msprime

n_hap = int(sys.argv[1]); prefix = sys.argv[2]
ts = msprime.sim_ancestry(samples=n_hap // 2, ploidy=2, sequence_length=10_000_000,
                          recombination_rate=1e-8, population_size=10_000,
                          random_seed=20251103)
ts = msprime.sim_mutations(ts, rate=1e-8, random_seed=20251104,
                           model=msprime.BinaryMutationModel())
code = np.array([[0, 1], [4, 2]], dtype=np.uint8)  # [hap1][hap2]
n_kept = 0; last = -1
with open(prefix + ".bin", "wb") as fb, open(prefix + ".pos", "w") as fp:
    for v in ts.variants():
        g = v.genotypes
        if g.max() > 1: continue
        f = g.mean()
        if min(f, 1 - f) < 0.05: continue
        pos = int(v.site.position) + 1
        if pos <= last: continue
        last = pos
        fb.write(code[g[0::2], g[1::2]].tobytes())
        fp.write("%d\n" % pos); n_kept += 1
print(n_hap, "haplotypes,", ts.num_sites, "sites,", n_kept, "kept", file=sys.stderr)
