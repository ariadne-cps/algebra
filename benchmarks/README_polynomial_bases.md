# Polynomial basis benchmarks

Build the existing `benchmarks` target (or `benchmark_polynomial_bases`)
in a Release build of Algebra. Run the resulting
`benchmark_polynomial_bases` executable; use its standard benchmarking
command-line options for repeatable measurements. Select the coefficient
precision with `--precision dp` (recommended for performance work),
`--precision mp128`, or `--precision dp,mp128` (default). The flag
applies to the entire executable; both approximate and validated cases
run for each selected precision, with adaptive searches for validated
coefficients only.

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
conversion cost is made. Approximate errors are formed in the working precision before conversion
to double for reporting; validated widths are likewise formed before
conversion. The certified range itself is also reported.

The monomial range baseline is interval Horner evaluation over the
centered box; Chebyshev uses its native coefficient bound and Bernstein
its coefficient hull. Neither conversion nor reporting is included in
native evaluation/range timing. Benchmark samples are not a CI
performance threshold.

Next increments: nonseparable and anisotropic cases, native arithmetic
and restriction/subdivision cost, bound quality after subdivision,
and measured results on a recorded host/build. The first increment
does not claim A4 completion or any speedup.

## Equal-partition validated bounding

The validated workloads additionally compare uniform bisection levels
0,1,2,3 along every physical axis (1, 2^n, 4^n, 8^n cells).
Monomial evaluates interval arguments on each original physical cell.
Chebyshev performs an affine pullback from the original centered
representation to each cell, then takes its native coefficient bound.
Bernstein recursively subdivides at one half in cyclic coordinate
order and bounds each child using its control hull. All three join
cell bounds by the minimum lower and maximum upper endpoints.
Conversion to the initial basis is excluded; cell construction,
restriction/subdivision and hull aggregation are included.

The common target is enclosure of [0,n] with both endpoint excesses
at most n/64, i.e. contained in [-n/64,n+n/64]. The search measures
actual total work through the first successful level, or through
level 3 if unsuccessful, recomputing each attempted level from the
original polynomial. Failed searches are explicitly reported and
must not be treated as faster successful algorithms. Fixed-level
measurements are separate, even after the target is met. This is a
uniform-budget comparison, not an adaptive branch-and-bound solver.
The benchmark verifies inclusion of the known extrema for every
fixed-level bound, not general proof of the numerical kernels.

For this separable bump Bernstein should achieve the analytic hull
after one bisection per axis in exact arithmetic. The measured
validated excess and runtime are still required; no result is assumed.

## Second workload: coupled anisotropic shifted bumps

For physical coordinates t_i in [-1,1], with zero-based axes, let

    s_i = (-1)^i
    g_i(t_i) = 1 - ((3*t_i - s_i)/4)^2
    f(t) = (product_i g_i(t_i)^(i+1))/2 + (g_0(t_0)+g_1(t_1))/4.

The dimensions are 2 and 3, with per-axis degrees (2,4) and (2,4,6).
The sum of a mixed product and additive terms is neither additively
nor multiplicatively separable across the physical axes: at g_0,g_1
in {0,1} and all other g_i=1 the four corner values are 0,1/4,1/4,1,
which violate both separability identities. Each g_i lies in [0,1],
vanishes at -s_i, and reaches 1 at s_i/3. The global range is [0,1],
attained when all g_i are zero or all are one, respectively. The
maximizer has non-dyadic coordinates, so no finite uniform dyadic
partition places the maximum on all cell boundaries. At the common
physical origin (unit coordinates 1/2), the analytic value is
((15/16)^(n*(n+1)/2) + 15/16)/2. All input coefficients and this
point reference are dyadic. Bernstein receives the same physical function after
t=2*u-1. Conversion, evaluation and fixed-level bounding measurements
retain the previous protocols and names under the new /coupled/ prefix.
The target is [-1/64,1+1/64], with the same level budget.

Measure native addition and multiplication with the distinct operand
q(t)=1+t_0*t_1. It is converted before timing. The reference values
at the physical origin are f(0)+1 and f(0), respectively. Report
result coefficient count and point error/validated width, checking
containment for validated arithmetic. No numerical evaluation,
conversion, or reporting is included in arithmetic timing. These are
eight additional DP/MP approximate/validated configurations, producing
48 native arithmetic timing records, 24 evaluations, eight pairs of
conversion timings, 12 ranges, 48 fixed-level partitions and 12 searches.
The original separable workload remains unchanged in scope and labels.
No actual benchmark results or claims of speedup yet.

## Validated adaptive bounding

Adaptive runs use the selected validated coefficient precision, on the
separable degree-eight workload and the shifted coupled workload in two
and three dimensions. DP and MP128 instantiate the same implementation.
The earlier uniform experiments use the same precision selector.
The input to every end-to-end measurement is the same centered monomial
polynomial. Chebyshev conversion uses from_monomial; Bernstein first
composes with t=2*u-1 and then converts to its native basis, so both costs
are included. The initial centered input creation is outside the timing.
Native timings exclude initial conversion, but include all search work,
including copying the Bernstein root into the owned partition.

Each leaf has a certified range; the leaves always partition the full
physical box. Sample the center and corners at the root and each child
center thereafter, using validated evaluation of the same original
monomial for all three methods. The smallest sampled upper endpoint
bounds the true minimum from above; the largest sampled lower endpoint
bounds the true maximum from below. Combine these with the smallest
leaf lower endpoint and largest leaf upper endpoint, respectively.
Stop only when both bracket widths, computed with upward rounding,
are at most the absolute tolerance 1/64. Analytic extrema are NOT
inputs to the search and are checked only after it returns. The root
corners are a general sampling rule, not selected from known extrema.

Select the splittable leaf with the largest unresolved endpoint gap,
using cyclic-axis midpoint bisection. Intersect each child bound with
its parent's bound. Monomial evaluates physical cell intervals,
Chebyshev restricts from the original native polynomial, Bernstein
subdivides its parent control net. All use the same search strategy,
point witness oracle, 512-leaf budget and depth cap of 24. A budget
or depth-limited result is still certified but is marked unconverged.
Selection scans the active leaves; this deliberately simple shared
implementation includes its O(leaves^2) worst-case overhead in timing
and is not a production solver or optimized priority queue.

Report independent native and end-to-end median timings, leaf counts,
bound calls, sample calls, convergence and both certified extremum
brackets/gaps. For monomial the two timings run the same operation
independently. The existing timer protocol remains unchanged (seven
samples and configured warmups); host metadata, batching and
dispersion are not yet added. Twelve adaptive records per selected
precision; no MP-specific adaptive optimization or changes to numerical
kernels.

## Native Chebyshev tensor product baseline (F4 performance revisit)

    cmake --build build --target benchmark_chebyshev_tensor_product --parallel
    build/benchmarks/benchmark_chebyshev_tensor_product --warmups 1 --summary median,min,max 2>&1 | tee chebyshev_tensor_product.log

Use local Release builds and preserve executable/checkout hashes. The
dense operand contains all total-degree modes with deterministic small
nonzero dyadic coefficients; it is synthetic, not an exported Function
model. The sparse operand is the exact normalized inner argument of
Function's coupled tanh profiling workload. Cross dimension 2/4,
grades 4/8/12/14, and native Bounds/Interval DP/MP128. Measure both
operand orders; include a distinct dense-dense product at grades 4/8
only, to control the baseline cost. 80 timing and quality rows, seven
samples each. Input creation, output metadata, and exact dyadic
point checks on {-1,0,1}^dimension are outside timing. The independent
mode-sign evaluator avoids using the polynomial evaluation implementation
as the oracle. These point checks are diagnostics, not a proof of
general certified arithmetic; existing and future kernel tests cover
uncertain coefficients, cancellation and raw roundoff independently.
Raw model storage remains suspended. No CI measurements; preserve
complete table lines by disabling Logger wrapping and capture stderr.
