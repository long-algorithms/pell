# Pell solver investigation: local prototype and benchmark harness

**Status: experimental.** Neither source file has been merged into `octonion/puzzles`.
This is a new, auditable prototype based on `continued/conway_full.cpp`, not a
byte-for-byte patch. Keep the existing source until the mathematical proof and
wider performance investigation are finished.

The target equation and output convention are

    y^2 - D*x^2 = 1,  D > 0 a nonsquare,  x,y > 0.

`full_fast` first decomposes `D = d*s^2` with `d` squarefree, then computes the
fundamental norm-one unit `u = y+x*sqrt(d)` by the shortcut-enabled Conway
form-reduction algorithm, and determines the **smallest** exponent `r` such
that the sqrt(d) coefficient of `u^r` is divisible by `s`. This exponent is
the LCM of the local orders modulo each `p^e || s`.

`cf_fast` is an independent ordinary-continued-fraction solver. It retains the
complete-quotient arithmetic in machine-word integers for D below 10^15,
tracks only the denominator convergents in GMP, and obtains the numerator by
an exact integer square root at the end.

## Quick start

    make
    ./full_fast 61 --expand
    ./full_fast 20 --expand
    ./cf_fast 61
    make test
    make bench

Requires GCC or Clang with C++17 support, `libgmp-dev`, `libgmpxx`, Python 3.
For Debian/Ubuntu, the relevant development package is `libgmp-dev`.

`full_fast D` prints the squarefree-unit coordinates and its required exponent
without expanding the final unit. `--expand` additionally constructs and
prints the full minimal Pell solution. **Use `--expand` for a fair end-to-end
comparison on nonsquarefree D.** `--no-shortcut` follows the longer reduction
until its residual is 1. `--force-gmp` uses GMP for the reduced-form state
instead of the faster machine-word path; this provides a second implementation
for testing and profiling. `--quiet` suppresses the output and timing messages.

## Mathematical basis of the modular order computation

Let `u = y+x sqrt(d)` have norm 1, and write `u^r=y_r+x_r sqrt(d)`.
For `p^e || s`, seek the least `r` with `x_r == 0 (mod p^e)`.

For the first modulus p, a known bound on r is:

    p=2:                      2
    p odd, p|d:               p
    p odd, p∤d:               (p - Jacobi(d,p)) / 2

The last bound follows from the order of the norm-one subgroup over F_p
(or F_{p^2}), because a square root of unity is ±1 for odd p.
The middle bound follows from the binomial expansion modulo p.
Factor the candidate bound, remove prime factors whenever modular exponentiation
proves that the smaller exponent works, and lift from `p` to `p^e` one level
at a time. At each lift, the new minimal exponent is either unchanged or
multiplied by p. All tests use **modular unit exponentiation**.

This replaces the original ad hoc `p=2` and `p=3` cases, and avoids
constructing huge non-modular powers just to test divisibility. It also avoids
reading an uninitialized `h` in `conway_full.cpp` for some e=1 branches.

## Cautions

* The `±1, ±2, ±4` shortcut formulas are only used after squarefree
  reduction. Applying them directly to arbitrary nonsquarefree D is unsafe:
  the direct shortcut path fails for D=20. This is why the production CLI
  intentionally has **no** `--direct` option.
* Factorization currently uses **trial division**. This is fine for the
  tested moderate-size values and many smooth multipliers, but may dominate
  large inputs; a production solver needs a faster certified factorization
  backend or a proven direct quadratic-order algorithm.
* The `y^2 - D*x^2 = 1` check validates the equation but not minimality.
  Fundamental-unit minimality relies on the correct reduced-form termination
  theorem and the minimal-order proof. Tests against an independent solver
  help catch errors but are not substitutes for those proofs.
* For enormous outputs the time to **print** the decimal digits is not
  included in the reported microseconds. Report expanded computation separately
  from I/O, with the same contract for competitors.
* No PARI or Rust crates were installed in the benchmark environment. We
  measured **only these compiled C++ implementations**, not PARI/Rust.

## Tests and benchmark protocol

`verify_faster.py` compares the **complete solution coordinates** of the
shortcut-enabled, squarefree/lift implementation with the independent
continued-fraction solver for consecutive small D, seeded random cases,
constructed squareful cases, and several long-period records. It also checks
a subset using the all-GMP reduced-form code and the unshortened reduction.

`benchmark_full_output.py` uses an explicit `--expand` for every Conway input
and adds `compute_us + expand_us`. It uses 3 fresh-process runs per implementation
and input, reporting the median. It tests selected difficult cases separately
from 28 randomly selected nonsquares in each of three ranges (fixed seed).
The Python script writes `benchmark_full_output_results.csv`.

Environment used for supplied results:

* CPU: AMD EPYC 9V74 virtualized, 5 vCPUs made available to container.
* GCC 14.2.0, `-O3 -std=c++17`, GMP supplied by Debian 13.
* Not a controlled single-core/frequency-pinned benchmark, and not the
  user's Ryzen 9 5950X.

In this environment, the tuned ordinary CF is generally **faster on random D**,
while shortcut-enabled Conway can be much faster for the record-type inputs.
Numbers vary across runs and hardware. Compare on the intended workstation
before optimizing either implementation further.

## External comparisons still needed

PARI/GP's `quadunit(4*D)` computes a fundamental unit in Z[sqrt(D)]; if it
has norm -1, square it. Compare the resulting norm-one unit with the output
of `./full_fast D --expand`. PARI documents its algorithm as based on ordinary
continued fractions. Benchmark PARI in a persistent GP session (not GP
startup for every input) and avoid including decimal printing in its timing.
For nonsquarefree discriminants, also test its documented maximal-order
`quadunit` + `quadunitindex` strategy. Rust `pell_equation` and `symplex`
should be benchmarked with persistent processes and identical expanded-output
contracts. No external timings are claimed in this package.

## Existing-source comparison

The package includes a verbatim copy of `continued/conway_strassen_free.cpp`
from the pre-existing source-check archive, to permit an old implementation
comparison. Build with:

    g++ -O3 -std=c++17 conway_strassen_free.cpp -o legacy_free -lgmpxx -lgmp
    python3 compare_legacy.py

That is the old non-shortcut scalar Conway version, **not** the exact original
`conway_full.cpp` source. Consequently these measurements should not be
labeled as a speedup over the original full implementation.
