"""Benchmark well19937c against Python's built-in ``random`` module.

Run from the repository root, with the package importable::

    python benchmarks/bench.py

The numbers reported in README.md were produced by this script.
"""

import random
import timeit

from well19937c import Well19937c

SINGLE_N = 200_000
BATCH_N = 1_000_000
REPEAT = 5


def bench(label, stmt, number, globals_=None):
    best = min(timeit.repeat(stmt, globals=globals_, number=number, repeat=REPEAT))
    ns = best / number * 1e9
    print("%-46s %10.1f ns/op" % (label, ns))
    return ns


def main():
    g = Well19937c(20210616)

    print("=" * 70)
    print("single-value calls (%d calls per timing)" % SINGLE_N)
    print("=" * 70)

    rnd = random.Random(20210616)
    g = Well19937c(20210616)

    base_rand = bench("random.random()", "rnd.random()", SINGLE_N, {"rnd": rnd})
    well_rand = bench("Well19937c.next_double()", "g.next_double()", SINGLE_N, {"g": g})
    print("  -> ratio %.2fx\n" % (well_rand / base_rand))

    base_gauss = bench("random.gauss(0, 1)", "rnd.gauss(0, 1)", SINGLE_N, {"rnd": rnd})
    well_gauss = bench("Well19937c.next_gaussian()", "g.next_gaussian()", SINGLE_N, {"g": g})
    print("  -> ratio %.2fx\n" % (well_gauss / base_gauss))

    base_nv = bench("random.normalvariate(0, 1)", "rnd.normalvariate(0, 1)",
                    SINGLE_N, {"rnd": rnd})
    print("  -> next_gaussian vs normalvariate: %.2fx\n" % (well_gauss / base_nv))

    print("=" * 70)
    print("batch generation (%d values per call)" % BATCH_N)
    print("=" * 70)

    import numpy as np
    rng_np = np.random.default_rng(20210616)

    base_batch = bench("list comp: [random.random() ...]",
                       "[rnd.random() for _ in range(BATCH_N)]", 1,
                       {"rnd": rnd, "BATCH_N": BATCH_N})
    well_batch = bench("Well19937c.uniforms(N)",
                       "g.uniforms(BATCH_N)", 1,
                       {"g": g, "BATCH_N": BATCH_N})
    print("  -> %.2fx\n" % (well_batch / base_batch))

    base_gb = bench("list comp: [random.gauss(0,1) ...]",
                    "[rnd.gauss(0, 1) for _ in range(BATCH_N)]", 1,
                    {"rnd": rnd, "BATCH_N": BATCH_N})
    well_gb = bench("Well19937c.gaussians(N)",
                    "g.gaussians(BATCH_N)", 1,
                    {"g": g, "BATCH_N": BATCH_N})
    print("  -> %.2fx\n" % (well_gb / base_gb))

    np_gb = bench("numpy: default_rng.standard_normal(N)",
                  "rng_np.standard_normal(BATCH_N)", 1,
                  {"rng_np": rng_np, "BATCH_N": BATCH_N})
    print("  (numpy reference: %.2fx vs our batch gaussians)\n"
          % (well_gb / np_gb))

    print("=" * 70)
    print("summary (per value)")
    print("=" * 70)
    print("uniform  : python %7.1f ns   well %7.1f ns" % (base_rand, well_rand))
    print("gaussian : python %7.1f ns   well %7.1f ns" % (base_gauss, well_gauss))
    print("uniform batch  : python %7.1f ns   well %7.1f ns"
          % (base_batch / BATCH_N, well_batch / BATCH_N))
    print("gaussian batch : python %7.1f ns   well %7.1f ns"
          % (base_gb / BATCH_N, well_gb / BATCH_N))


if __name__ == "__main__":
    main()
