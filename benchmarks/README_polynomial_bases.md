# Polynomial basis benchmarks

Build the existing `benchmarks` target (or `benchmark_polynomial_bases`)
in a Release build of Algebra. Run the resulting
`benchmark_polynomial_bases` executable; use its standard benchmarking
command-line options for repeatable measurements.

## First workload: separable centered bumps

The common physical polynomial on [-1,1]^n is

    f(t) = sum_i (1-t_i^2)^k

with k=1,2,3,4 (per-axis degrees 2,4,6,8), true univariate
storage and multivariate dimensions 1,2,3, DP/MP128 and
approximate/validated coefficients. Bernstein uses u=(t+1)/2;
its monomial conversion input is generated directly with t=2*u-1.
This is the same physical polynomial, not the same coefficient
array interpreted in different coordinates.

At t_i=1/2 (u_i=3/4), the analytic value is n*(3/4)^k.
The exact full-box range is [0,n]. Validated computations must
enclose the analytic point and both known extrema. These checks
are diagnostics for the workload, not proofs of the implementations.
Approximate errors are reported as diagnostics, not certificates.

Report median nanoseconds for native evaluation, monomial-to-native
basis conversion and validated range; time per stored coefficient,
number of coefficients and inline coefficient bytes
(count*sizeof(coefficient type)). Inline bytes exclude heap allocation,
index storage, capacity and MP limbs: they are a storage proxy, not
resident memory. Conversion timings exclude preparation of the two
coordinate-specific monomial inputs; no claim about end-to-end domain
conversion cost is made. Approximate errors and validated widths are
displayed as doubles, and the certified range itself is also reported.

The monomial range baseline is interval Horner evaluation over the
centered box; Chebyshev uses its native coefficient bound and Bernstein
its coefficient hull. Neither conversion nor reporting is included in
native evaluation/range timing. Benchmark samples are not a CI
performance threshold.

Next increments: nonseparable and anisotropic cases, native arithmetic
and restriction/subdivision cost, bound quality after subdivision,
and measured results on a recorded host/build. The first increment
does not claim A4 completion or any speedup.
