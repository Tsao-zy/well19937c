# well19937c

[![License: Apache 2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.8%20%7C%203.9%20%7C%203.10%20%7C%203.11%20%7C%203.12-blue.svg)](https://www.python.org)
[![Platform](https://img.shields.io/badge/platform-Windows%20%7C%20Linux%20%7C%20macOS-lightgrey.svg)](#requirements)
[![Bit-exact](https://img.shields.io/badge/bit--exact-commons--math3%203.6.1-success.svg)](#correctness)

A C extension that reproduces
[`org.apache.commons.math3.random.Well19937c`](https://commons.apache.org/proper/commons-math/javadocs/api-3.6.1/org/apache/commons/math3/random/Well19937c.html)
**bit for bit**, at native speed.

If a Java service generates its Monte-Carlo paths with commons-math3 and a
Python service has to reproduce them exactly — for reconciliation, audits, or
a gradual port — the sequences have to agree to the last bit. They do not by
default: the seeding routine, `nextDouble()`, `nextGaussian()` and even the
`FastMath` transcendentals all differ from their Python/Boost/libm
counterparts. This package implements each of them the way commons-math3 does.

```python
>>> from well19937c import Well19937c
>>> g = Well19937c(20210616)
>>> g.next_gaussian()
0.18777755005217356
```

That is the same value `new Well19937c(20210616).nextGaussian()` returns in
Java, and the following values match too, bit for bit.

## Contents

- [Why not just use `random` or `numpy`](#why-not-just-use-random-or-numpy)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start](#quick-start)
- [API reference](#api-reference)
- [Performance](#performance)
- [Correctness](#correctness)
- [Development](#development)
- [License and attribution](#license-and-attribution)

## Why not just use `random` or `numpy`

| Concern | `random` / `numpy` | this package |
|---|---|---|
| Reproduces a Java commons-math3 stream | no | **yes, bit for bit** |
| Uniform doubles | `random.random()` | `next_double()` |
| Gaussians | `random.gauss()` (polar method) | `next_gaussian()` (Box-Muller, cached) |
| Gaussian speed, per value | ~360 ns | **~73 ns** |
| Gaussian speed, batch | ~420 ns/value | **~46 ns/value** |

The speed advantage is a side effect of matching the Java algorithm: Python's
`random.gauss` rejects samples in the polar method, while commons-math3's
Box-Muller always produces two values per two uniforms.

`numpy.random.Generator.standard_normal` is faster still (~9 ns/value,
vectorised ziggurat) but cannot reproduce the Java sequence, so it is not an
option when compatibility is the point.

## Requirements

- CPython 3.8 or newer
- A GCC-compatible C compiler (`gcc` or `clang`)
  - Linux and macOS ship one.
  - On Windows, MinGW-w64 must be on `PATH` (`choco install mingw`, or the
    MinGW toolchain bundled with CLion). The build invokes `gcc` directly.
    MSVC is not supported yet: the generated `ln_mant_table.h` uses C99
    hexadecimal float literals, which MSVC does not accept.
- `numpy` (optional, only for the batch helpers)

## Installation

```console
$ pip install .
```

Building a wheel requires `wheel` and `setuptools`; pip installs them
automatically in an isolated build environment.

For development, build in place and run the tests without installing anything:

```console
$ python setup.py build_ext --inplace
$ PYTHONPATH=src python -m unittest discover -s tests
```

Or install in editable mode:

```console
$ pip install -e .
```

If your environment has no network access for build isolation, use
`pip install --no-build-isolation .` with `setuptools` and `wheel` already
installed, or skip pip entirely and use `python setup.py build_ext --inplace`.

## Quick start

```python
from well19937c import Well19937c

g = Well19937c(20210616)          # same as new Well19937c(20210616)

# --- single values (C call, no Python wrapper overhead) ---
g.next_gaussian()                 # Java nextGaussian()
g.next_double()                   # Java nextDouble()
g.next_raw()                      # Java nextInt(), returned unsigned

# --- batch: one C call, fills a numpy array ---
arr = g.gaussians(1_000_000)                 # float64
arr = g.gaussians(1_000_000, mu=0, sigma=2)  # scaled
arr = g.uniforms(1_000_000)                  # float64 in [0, 1)
arr = g.raw(1_000_000)                       # uint32

# --- in place, no allocation ---
import numpy as np
buf = np.empty(1_000_000)
g.fill_gaussian(buf)

# --- drop-in names for code written against random.Random ---
g.random()          # == next_double()
g.gauss(0, 1)       # == mu + sigma * next_gaussian()

# --- reproducibility ---
state, index = g.get_state()
g.set_state(state, index)
clone = g.copy()
g.seed(123)         # reseed exactly like new Well19937c(123)
```

Module-level shortcuts:

```python
import well19937c

well19937c.gaussians(20210616, 10)   # Well19937c(20210616).gaussians(10)
well19937c.uniforms(20210616, 10)
well19937c.raw(20210616, 10)
```

Replacing a Java helper such as
`RandomGeneratorUtils.singleSeedGenerator(int seed, int n)`:

```python
def single_seed_generator(seed: int, n: int):
    return Well19937c(seed).gaussians(n)
```

## API reference

### `Well19937c(seed=0)`

| method | Java equivalent | returns |
|---|---|---|
| `next_raw()` | `nextInt()` | `int`, 0 .. 2³²−1 |
| `next_double()` / `random()` / `uniform()` | `nextDouble()` | `float` in `[0, 1)` |
| `next_gaussian()` / `normal()` | `nextGaussian()` | `float` |
| `gauss(mu=0.0, sigma=1.0)` | — | `mu + sigma * next_gaussian()` |
| `seed(seed)` | `setSeed(int)` | `None` |
| `copy()` | — | independent generator |
| `get_state()` | — | `(bytes, int)` |
| `set_state(state, index)` | — | `None` |

### Batch helpers (require numpy)

| method | fills | dtype |
|---|---|---|
| `gaussians(n, mu=0.0, sigma=1.0)` | normal deviates | `float64` |
| `uniforms(n)` | uniform deviates in `[0, 1)` | `float64` |
| `raw(n)` | raw 32-bit words | `uint32` |
| `fill_gaussian(buf)` | any writable 8-byte buffer | in place |
| `fill_double(buf)` | any writable 8-byte buffer | in place |
| `fill_raw(buf)` | any writable 4-byte buffer | in place |

`fill_*` accepts anything supporting the buffer protocol with the right item
size — `numpy` arrays, `array.array`, `memoryview`.

`gaussians(n, mu, sigma)` scales as `out = mu + sigma * out`, so it matches
`mu + sigma * next_gaussian()` bit for bit.

## Performance

Python 3.8, MinGW gcc 8.1, `-O3`, 1 000 000 values per batch measurement and
200 000 calls for the per-call ones:

| operation | Python `random` | well19937c | ratio |
|---|---|---|---|
| uniform, per call | 35.7 ns | 37.9 ns | 1.06x |
| gaussian, per call | 361.4 ns | **72.8 ns** | 0.20x |
| uniform, batch | 72.4 ns/value | **12.9 ns/value** | 0.18x |
| gaussian, batch | 423.4 ns/value | **45.8 ns/value** | 0.11x |

Reproduce with:

```console
$ python benchmarks/bench.py
```

## Correctness

The reference vectors in `tests/data/reference_vectors.json` are generated by
`tools/GenerateReferenceVectors.java` running against the real commons-math3
3.6.1 jar. Gaussian values are compared as IEEE-754 bit patterns, so a
one-ULP difference fails the suite.

Verified bit-identical for 100 000 consecutive values (raw words and
Gaussians) against commons-math3 3.6.1 and 3.5.

Three things had to be ported rather than delegated to the platform:

1. **Seeding.** `AbstractWell.setSeed(int[])` widens the previous state word
   from `int` to `long` before the xor/shift, so the arithmetic is
   sign-extended 64-bit, not unsigned 32-bit. This changes the state from the
   third word onwards.
2. **`nextDouble()`.** commons-math3 builds it from two `next(26)` draws as
   `((next(26) << 26) | next(26)) * 2^-52`, not from a single 53-bit draw.
3. **`FastMath.sin`, `FastMath.cos`, `FastMath.log`.** commons-math3 uses its
   own implementations; they differ from glibc/MinGW libm by 1 ULP for a small
   fraction of inputs (~0.1% for `sin`, rarer for `log`). Without porting them,
   roughly one Gaussian value in a thousand would differ in the last bit.
   `src/well19937c/ln_mant_table.h` is the table those functions need,
   generated from the Java class.

`setup.py` compiles with `-ffp-contract=off`; contracting `a*b+c` into an FMA
would change the rounding and break the match.

## Development

```console
$ python setup.py build_ext --inplace      # build the extension
$ PYTHONPATH=src python -m unittest discover -s tests   # run the suite
$ PYTHONPATH=src python benchmarks/bench.py             # benchmark
```

With the package installed (`pip install -e .`) the `PYTHONPATH` is not needed.

Layout:

```
src/well19937c/_well19937c.c        the extension (self-contained, no Boost)
src/well19937c/ln_mant_table.h      generated LN_MANT table for FastMath.log
src/well19937c/__init__.py          public API and numpy helpers
src/well19937c/_well19937c.pyi      type stubs
tests/                              unit tests and Java reference vectors
benchmarks/bench.py                 benchmark against random
tools/*.java                        regenerate reference vectors and tables
```

Regenerating `ln_mant_table.h` or the reference vectors requires the
commons-math3 jar on the classpath; see the header comments in `tools/`.

See [CONTRIBUTING.md](CONTRIBUTING.md) for the workflow and
[CHANGELOG.md](CHANGELOG.md) for release history.

## License and attribution

Apache License 2.0 — see [LICENSE](LICENSE).

`_well19937c.c` contains a C port of algorithms from
[Apache Commons Math](https://commons.apache.org/proper/commons-math/),
Copyright 2003-2016 The Apache Software Foundation, also Apache-2.0. See
[NOTICE](NOTICE) for the details.

WELL19937c itself is described in F. Panneton, P. L'Ecuyer and
M. Matsumoto, *Improved Long-Period Generators Based on Linear Recurrences
Modulo 2*, ACM TOMS 32(1), March 2006.
