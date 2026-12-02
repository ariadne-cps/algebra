# Matrix functions and dissipative semigroup bounds

## Scope and development journal

This work is the Algebra-layer contribution to the stiff validated
integration and symbolic-remainder project. It is independent of
Geometry, Function, Integration, Evolution, and ARCH. The spectral
infrastructure in [eigen_decomposition_design.md](eigen_decomposition_design.md)
is available to discover useful coordinates and spectral clusters, but
matrix functions must also work for singular, defective, and nonnormal
matrices without an eigenbasis.

The three development stages are:

1. Matrix exponential (initial implementation in this change).
2. Matrix phi functions, including singular matrices.
3. Logarithmic norms and dissipative semigroup bounds.

### 2026-12-02 — Initial exponential backend

The starting Algebra revision is
`250ecf003b281419949aa70d8b6a2fb174beb337` (main and the initial stiffness
branch). The new backend deliberately establishes a simple, independent
rigorous reference before optimizing for stiffness. No general
eigendecomposition or fully validated Schur factorization is required.
The existing matrix templates already provide `sup_norm` and `log_norm`
(in `matrix.tpl.hpp`); stage 3 must audit and reuse or generalize these
rather than introduce a redundant norm implementation.

## 1. Public interface

`MatrixExponential<P, PR>(precision)(A)` returns
`MatrixExponentialResult<P, PR>`. The result contains a
`MatrixExponentialStatus` and optional matrix data.

- ApproximateTag, with FloatApproximation<PR>: a numerical approximation.
- ValidatedTag, with FloatBounds<PR>: an entrywise enclosure of exp(A)
  for **each** real point matrix in the input interval family.
- DoublePrecision and MultiplePrecision use the same template, with
  the corresponding scalar arithmetic and explicit precision conversion.
- SUCCESS means finite result data; it does not promise a specified final
  tolerance or a useful enclosure width. INCONCLUSIVE means no finite
  result was established within the numerical limits, not nonexistence of
  the matrix exponential. Zero order is UNSUPPORTED_DIMENSION; nonsquare
  matrices violate the precondition.
- Intermediate overflow or nonfinite arithmetic is not silently accepted.
  The implementation catches standard arithmetic overflow exceptions;
  other backend exceptions remain visible to the caller.

The enclosure covers coherent exponential matrices; independently picking
entries from it does not necessarily describe an actual exponential.

## 2. Algorithms and proof obligations

### Diagonal and triangular structure

For a diagonal A, exp(A) is diagonal with entries exp(A_ii). Scalar
exponentials use the corresponding numeric paradigm. For a triangular
matrix, its exponential retains triangular structure and has these same
diagonal entries. The triangular path restores exact structural zeros
and evaluates the diagonal independently at each squaring stage. An
interval containing zero does not establish a structural zero.

### General dense matrices

For B=A/2^s, choose s until a bound r on the induced infinity norm is
at most 1/2. The computation scales using arithmetic division by two
rather than converting a floating norm to a machine integer logarithm.
In ValidatedTag the upper endpoint of each absolute row sum is taken;
the maximum is a certified norm bound. The scaled matrix encloses each
scaled input matrix even if precision conversion or scaling is rounded.

Construct

    P_m(B) = I + B + B^2/2! + ... + B^m/m!

with the recurrence T_(k+1)=T_k B/(k+1). The infinity norm tail satisfies

    ||exp(B)-P_m(B)||_inf
      <= sum_(k=m+1)^infinity r^k/k!
      <= 2 r^(m+1)/(m+1)!,

because successive scalar terms have ratio at most 1/2. The scalar tail
is accumulated with outward arithmetic and its upper endpoint is used
to inflate every matrix entry symmetrically. Entrywise inflation follows
from the infinity norm bound. The working tail threshold is epsilon/16
at the scaled argument; it does not bound the final squaring error.
Approximate arithmetic uses the same truncation criterion without
rigorous inflation.

After enclosing exp(B), perform s successive matrix squarings:

    exp(A) = exp(B)^(2^s).

Each outward matrix product contains the square of each coherent
represented exponential. Hence induction proves the interval-family
claim even though dependency is lost in the product. For triangular
inputs the scalar diagonal and exact zero identities are also valid
for every coherent point matrix, so replacing those entries preserves
inclusion. The implementation uses bounded scaling and Taylor degree
budgets (2048 and 4096 respectively).

The approximate path computes the same mathematical expression at the
requested precision, without claiming a certified backward/forward
error. The method is Taylor-based; it is not the Pade selection algorithm
from Higham (2005).

## 3. Stiffness and limitations

This initial implementation is not an optimized stiff exponential.
Large interval families and nonnormal matrices can yield substantial
dependency widening during squaring, or an inconclusive outcome.
Separate fast/slow blocks, a verified change of basis and bounds
exploiting dissipativity can improve this in later work. In particular,
an approximate Schur form cannot be used as if it were an exact
factorization: a candidate change of basis must be certified invertible,
and the transformed matrix/residual must be enclosed rigorously.

The validated backend presently encloses the complete matrix
exponential at a fixed matrix argument. It does not construct a
time-parameterized validated flow patch, integrate a nonlinear
residual, or support hybrid events. Those are downstream obligations.

Stage 2 must implement phi functions without division by A. For example,
the upper-right block of

    exp([ A I ; 0 0 ])

is phi_1(A). This holds for singular A, including the conservation
direction in Robertson and autonomous clock variables. The initial
exponential provides a reference backend for the augmented-matrix
identity; a more efficient direct phi recurrence can be compared later.

Stage 3 must distinguish a logarithmic norm from the spectral abscissa.
For an induced norm, a certified mu(A) supplies

    ||exp(t A)|| <= exp(t mu(A)), t >= 0.

A single upper bound for a family needs to cover every point matrix.
Nonnormal transient growth and weighted/block norms will require
explicit handling rather than relying solely on eigenvalues.

## 4. Tests and measurements

The added C++ test target `test_matrix_exponential` exercises both
DoublePrecision and MultiplePrecision (80 bits). Analytic references
include identity, diagonal interval families, singular nilpotent and
defective Jordan matrices, a rotation generator and a rotated
dissipative matrix with eigenvalues -1 and -1000. The stiff test also
limits enclosure width; a useless broad bound should not count as a
numerical success. A dense interval family contains known diagonal and
nilpotent members. Sampling or approximate comparisons supplement but
do not replace the analytic inclusion proof.

The benchmark target `benchmark_matrix_exponential` uses the project's
Benchmarking runner. It reports per-call median time for four workloads
at DP and MP128, in both paradigms; validated enclosure-width diagnostics
are approximate observations, not proof data. Matrix construction is
excluded. A failed computation is not reported as a successful timing.

Suggested checks from a configured build directory:

    cmake --build . --target test_matrix_exponential benchmark_matrix_exponential
    ctest -R '^test_matrix_exponential$' --output-on-failure
    ./benchmarks/benchmark_matrix_exponential
    ctest -LE python --output-on-failure

**Verification status:** the first implementation and tests have been
prepared from source inspection. Build, CTest, formatting and benchmark
execution are not yet established. The development environment cannot
clone GitHub dependencies, and the existing branch-filtered push
workflows do not include stiffness. Record actual measurements and any
corrections here before declaring the stage complete. Python bindings
are deliberately deferred until the initial C++ interface is verified.

## 5. References

- N. J. Higham, *Functions of Matrices: Theory and Computation*, SIAM,
  2008, Chapter 10. https://doi.org/10.1137/1.9780898717778
- N. J. Higham, "The Scaling and Squaring Method for the Matrix
  Exponential Revisited", SIAM Journal on Matrix Analysis and
  Applications 26(4), 1179–1193, 2005.
  https://doi.org/10.1137/04061101X
- See the spectral design document for Householder, Francis, Wilkinson
  and Schur reordering references. This first backend does not depend
  on those algorithms.


### 2026-12-02 — Clang 16 warning-as-error correction

The Release benchmark build reported `-Wshadow` for the local constant
`two`, which shadows `Ariadne::two` declared in `numeric/twoexp.hpp`.
Rename it to `two_value` in both the exponential implementation and
the test to prevent the analogous diagnostic. No algorithm, tolerance,
or test assertion changes. Compilation and test execution after this
correction remain to be verified.

### 2026-12-02 — Apple Clang switch-default correction

The macOS arm64 Release benchmark build rejected both workload switches
under `-Werror,-Wswitch-default`, despite all declared enumeration values
being handled. Add explicit default branches throwing
`std::invalid_argument` in `matrix_for` and `label`. The existing four
workloads and all numerical algorithms and test expectations remain
unchanged. The benchmark build and test results after this correction
remain to be established.


## 6. Matrix phi functions — augmented-exponential reference

### 2026-12-02 — Initial implementation

At commit 3a25dda, macOS, Windows and Sanitizers workflows completed
successfully; Ubuntu and Coverage were still running and Format had
failed when inspected. These are observations, not a complete clean CI
claim. The next development stage starts from this corrected backend.

The public class MatrixPhiFunctions<P, PR>(precision) accepts a square
matrix A and an unsigned maximum_order p. Its result has the existing
MatrixExponentialStatus and optional vector of matrices indexed from 0
through p. ValidatedTag encloses each phi_k for every coherent input
matrix; correlations between the returned matrices are not represented.

For all k >= 0,

    phi_k(A) = sum_(j>=0) A^j / (j+k)!.

Define the (p+1)-by-(p+1) block matrix M with n-by-n blocks:

    [ A I 0 ... 0 ]
    [ 0 0 I ... 0 ]
    [ 0 0 0 ... I ]
    [ 0 0 0 ... 0 ]

where the identity occupies each first block superdiagonal. The
first block row of exp(M) is [phi_0(A), ..., phi_p(A)]. Indeed,
the (0,k) block of M^j is A^(j-k) for j >= k and zero otherwise;
summing gives the claimed entire function. The construction avoids
division by A, including for singular, defective, and nonnormal
matrices. For p=0, delegate directly to MatrixExponential.

This is the full-matrix version of the augmentation identity described
by A. H. Al-Mohy and N. J. Higham, "Computing the Action of the Matrix
Exponential, with an Application to Exponential Integrators", SIAM
Journal on Scientific Computing 33(2), 488-511 (2011), Section 2,
https://doi.org/10.1137/100788860. We do not implement their action
algorithm or claim its numerical performance.

The reference uses the existing outward-rounded matrix exponential
without any new approximation theorem. Precision conversion encloses the
input for ValidatedTag. Extracting blocks from a certified exponential
preserves the enclosure property. Dimension and matrix entry-count
overflow are checked before allocation; allocation failures propagate.
The algorithm may return wide enclosures or INCONCLUSIVE. Its dense
products cost O(((p+1)n)^3); this reference is intentionally simple.

A subsequent direct implementation can use the doubling recurrence,
obtained by splitting the integral definition of phi_k at 1/2:

    phi_0(2B) = phi_0(B)^2
    phi_k(2B) = 2^(-k) [ exp(B) phi_k(B)
                         + sum_(j=1)^k phi_j(B)/(k-j)! ], k>=1.

A direct implementation should use certified scaled Taylor tails and
outward arithmetic for the entire recurrence, and retain the augmented
reference for independent comparisons. This is future work, not the
algorithm delivered in this stage. Neither implementation should rely
on A^(-1)(phi_(k-1)(A)-I/(k-1)!).

### Tests and benchmark

The added test_matrix_phi_functions target tests orders 0 through 4
for DP and MP80, with analytic nilpotent and zero matrices, an interval
nilpotent family, a dense stiff singular matrix with eigenvalues 0 and
-1000, and a rotation generator. The stiff test checks both accuracy
and enclosure width. Order zero is compared to the exponential API.
All reference formulas avoid inversion of a singular matrix.

The added benchmark_matrix_phi_functions target measures orders 1 and
3 on diagonal, rotated stiff, Jordan and rotation workloads, with
DP and MP128 and both paradigms. Validated width diagnostics refer to
the highest requested order. No performance results are asserted yet.

    cmake --build . --target test_matrix_phi_functions benchmark_matrix_phi_functions
    ctest -R '^test_matrix_(exponential|phi_functions)$' --output-on-failure
    ./benchmarks/benchmark_matrix_phi_functions

Status: implementation prepared from source inspection. Compilation,
CTest, benchmark execution and formatting of this change remain to be
verified. Python bindings remain deferred until the C++ APIs stabilize.


### 2026-12-02 — Direct phi backend

The augmented-reference commit a5ca3e8 passed Ubuntu, macOS, Windows,
Sanitizers and Coverage workflows. Format failed; this change does not
claim a clean formatting check or alter the formatting tooling.

Add MatrixPhiFunctionsMethod::{AUGMENTED,DIRECT}, selected in the solver
constructor. Existing calls keep the AUGMENTED default until measurements
justify changing it. Both methods return the same result contract;
order zero still delegates to MatrixExponential. The direct backend
shares the exponential's precision-aware finite, structural and norm
helpers through friendship, with no change to the original exponential
algorithm.

For B=A/2^s with r >= ||B||_inf and r <= 1/2, compute T_j=B^j/j!
once per degree, starting at I, and multiply by the recursively generated
scalar j!/(j+k)! to obtain the terms for each phi_k. The initial term
is I/k!, formed by divisions rather than an integer factorial.

At degree m, the common exponential tail is at most
2*r^(m+1)/(m+1)!. For order k, divide this upper bound by
(m+2)...(m+1+k) to get the corresponding tighter certified tail.
In validated arithmetic all these scalar operations, matrix products,
entrywise sums and symmetric tail inflations are outward-rounded.
The shared stopping criterion is epsilon/16 for the exponential tail
at the scaled argument; it is not a final tolerance guarantee.

For k>=1, use

    phi_k(B) = integral_0^1 exp((1-theta)B) theta^(k-1)/(k-1)! dtheta.

Split the integral for phi_k(2B) at theta=1/2. Substitute
theta=u/2 in the first half, and theta=(1+u)/2 in the second.
The binomial expansion of (1+u)^(k-1) then gives

    phi_k(2B) = 2^(-k) [ phi_0(B) phi_k(B)
                         + sum_(j=1)^k phi_j(B)/(k-j)! ].
    phi_0(2B) = phi_0(B)^2.

Update orders from p down to 1, then order 0. This preserves the
old-scale arguments required by every identity and avoids a second
vector of matrices. Outward arithmetic proves enclosure by induction
even when dependencies between phi functions are lost. Preserve
triangular structural zeros in all orders and restore the exact
scalar exponential diagonal of phi_0 at every scale. A triangular
zero diagonal maps to 1/k!, also restored for higher orders.

For m Taylor terms and s squarings, the direct backend uses m+s(p+1)
matrix products of order n (up to the convention for m), with
O((mp+sp^2)n^2) additional scalar/matrix-entry work and O((p+1)n^2)
storage. The augmented backend uses products of order (p+1)n. This
is a complexity comparison, not a measured speedup. Interval
dependency, nonnormality, very large order and precision still
require empirical evaluation; direct results are not promised to
be tighter than augmented results.

Reference for the integral representation and exponential integrators:
M. Hochbruck and A. Ostermann, "Exponential integrators",
Acta Numerica 19, 209-286 (2010),
https://doi.org/10.1017/S0962492910000048. The specific doubling
formula is derived explicitly above.

All previous analytic phi tests now run both methods at DP and MP80,
without changing their expected results. A dense nonnormal 3x3
similarity example compares both validated outputs for overlap and
approximate outputs for agreement for orders 0 through 5. Overlap
is a consistency check, not an independent proof of inclusion.
The benchmark compares both methods for the same workloads,
orders and precisions (64 configurations).

No build, CTest, format application or benchmark measurements for
this new change have been executed in the assistant environment.
Select the production default only after the comparison is measured.


### 2026-12-02 — MSVC integer conversion correction

The Windows Release benchmark compilation reports C4244 (promoted
to C2220 by /WX) at the inverse-factorial and Taylor-weight scalar
constructions for FloatMPApproximation. SizeType is wider than
unsigned on Windows and selects a constructor requiring a conversion
to double. Explicitly convert the phi index k to unsigned at all
three scalar-construction sites, including the validated tail
denominator. This conversion is lossless: block_count is formed
from the public unsigned maximum_order plus one, and all three
loops have k < block_count. Keep the matrix indices as SizeType.
The change neither modifies the formulas nor relaxes warnings or
test expectations. CI after this change remains to be verified.


### 2026-12-02 — User-supplied exponential and phi measurements

These are user-supplied median nanoseconds per call. Exact hardware,
compiler, build type, and checked-out revision were not reported.
The phi output contains both algorithms introduced in e128efe.
Measurements were not independently rerun.

| Exponential workload | DP approximate | DP validated | MP128 approximate | MP128 validated | DP reported maximum width |
|---|---:|---:|---:|---:|---:|
| Diagonal | 555.667 | 2680.33 | 38791.7 | 67236 | 2.22045e-16 |
| Rotated stiff | 14625 | 32250 | 125611 | 314903 | 8.63726e-13 |
| Jordan | 13819.7 | 64389 | 195833 | 423014 | 2.48816e-21 |
| Rotation | 8125 | 46069.3 | 55305.3 | 168542 | 2.22045e-15 |

All four exponential MP128 widths were reported as zero. The rotated
stiff 2x2 workload has eigenvalues -1 and -1000. DP validation costs
about 2.21 times the approximate runtime, with a reported width below
1e-12. This is a result for a point matrix, not for general stiff
systems or a complete integrator.

#### Phi timing comparison

| Arithmetic | Workload | p | AUGMENTED ns | DIRECT ns | Speedup |
|---|---|---:|---:|---:|---:|
| DP approximate | Diagonal | 1 | 62125 | 9583.33 | 6.48 |
| DP approximate | Diagonal | 3 | 346430 | 16486.3 | 21.01 |
| DP approximate | Rotated stiff | 1 | 50750 | 10152.7 | 5.00 |
| DP approximate | Rotated stiff | 3 | 351125 | 18694.7 | 18.78 |
| DP approximate | Jordan | 1 | 42291.7 | 9944.67 | 4.25 |
| DP approximate | Jordan | 3 | 279431 | 17041.7 | 16.40 |
| DP approximate | Rotation | 1 | 27652.7 | 5541.67 | 4.99 |
| DP approximate | Rotation | 3 | 188708 | 8430.67 | 22.38 |
| DP validated | Diagonal | 1 | 307653 | 60444.3 | 5.09 |
| DP validated | Diagonal | 3 | 1903210 | 103722 | 18.35 |
| DP validated | Rotated stiff | 1 | 188167 | 26958.3 | 6.98 |
| DP validated | Rotated stiff | 3 | 1469690 | 45958.3 | 31.98 |
| DP validated | Jordan | 1 | 224194 | 44430.7 | 5.05 |
| DP validated | Jordan | 3 | 1716920 | 80416.7 | 21.35 |
| DP validated | Rotation | 1 | 163778 | 28416.7 | 5.76 |
| DP validated | Rotation | 3 | 1242680 | 37472 | 33.16 |
| MP128 approximate | Diagonal | 1 | 178625 | 121556 | 1.47 |
| MP128 approximate | Diagonal | 3 | 533542 | 165111 | 3.23 |
| MP128 approximate | Rotated stiff | 1 | 150014 | 91625 | 1.64 |
| MP128 approximate | Rotated stiff | 3 | 584583 | 165695 | 3.53 |
| MP128 approximate | Jordan | 1 | 181958 | 135306 | 1.34 |
| MP128 approximate | Jordan | 3 | 587958 | 184806 | 3.18 |
| MP128 approximate | Rotation | 1 | 92583.3 | 45708.3 | 2.03 |
| MP128 approximate | Rotation | 3 | 388875 | 76708.3 | 5.07 |
| MP128 validated | Diagonal | 1 | 692875 | 342333 | 2.02 |
| MP128 validated | Diagonal | 3 | 3303790 | 499055 | 6.62 |
| MP128 validated | Rotated stiff | 1 | 809958 | 297361 | 2.72 |
| MP128 validated | Rotated stiff | 3 | 5068890 | 527278 | 9.61 |
| MP128 validated | Jordan | 1 | 704486 | 375514 | 1.88 |
| MP128 validated | Jordan | 3 | 3306000 | 570194 | 5.80 |
| MP128 validated | Rotation | 1 | 462653 | 164750 | 2.81 |
| MP128 validated | Rotation | 3 | 2627720 | 268306 | 9.79 |

DIRECT wins all 32 paired timing configurations. Geometric mean
speedups (AUGMENTED time divided by DIRECT time) are 10.00 for DP
approximate, 12.00 for DP validated, 2.43 for MP128 approximate,
and 4.24 for MP128 validated. The measured DP validated order-three
rotated stiff case improves from 1469.69 us to 45.9583 us (31.98x).

#### Reported highest-order phi widths

| Workload | p | DP augmented width | DP direct width | MP128 augmented reported width | MP128 direct reported width |
|---|---:|---:|---:|---:|---:|
| Diagonal | 1 | 2.9976e-15 | 2.10942e-15 | 1.04252e-38 | 0 |
| Diagonal | 3 | 2.44249e-15 | 4.71845e-16 | 2.89884e-38 | 0 |
| Rotated stiff | 1 | 1.25744e-12 | 6.2117e-13 | 0 | 0 |
| Rotated stiff | 3 | 3.30805e-13 | 6.70575e-14 | 0 | 0 |
| Jordan | 1 | 2.13718e-15 | 1.83187e-15 | 2.19484e-39 | 0 |
| Jordan | 3 | 1.73472e-15 | 7.49401e-16 | 9.1651e-39 | 0 |
| Rotation | 1 | 4.66294e-15 | 1.55431e-15 | 0 | 0 |
| Rotation | 3 | 1.02696e-15 | 2.77556e-16 | 0 | 0 |

DIRECT has smaller reported maximum widths in all eight DP cases.
These are old display diagnostics for the highest requested order,
not joint bounds for every phi order. Zero MP128 widths do not
demonstrate exactness. The old diagnostic subtracts two endpoints
after separate double conversions and thus loses native precision.

#### Instrumentation and verification

Commit f356d39 computes the endpoint difference with upward rounding
before conversion to double in both benchmarks. A displayed width can
still underflow outside the double exponent range. In the analytic
width regression tests, compare the raw upward-rounded difference
against a lower bound on 1/100000000 at native precision. The numerical
threshold and enclosure algorithms are unchanged. Rerun the
measurements to assess actual MP widths.

Commit 26d06ce passed Ubuntu, macOS, Windows, Sanitizers and the
Coverage workflow. Format failed; Codecov separately reported patch
coverage 75.66% and project coverage 96.57%. The MSVC conversion
correction is therefore functionally verified on the CI matrix.
The benchmark timing evidence supports DIRECT as the production
default; retain AUGMENTED as an independent reference. Further
semantic tests should precede the default change. No local execution
of the diagnostic correction has been performed by the assistant.


### 2026-12-02 — Select DIRECT as the production default

The user has explicitly deferred Format and Codecov coverage thresholds
until consolidation; compilation, functional tests and Sanitizers remain
required. Do not modify the workflows or apply formatting on the user's
behalf. The previous cross-platform functional CI (26d06ce) and the
32 paired benchmark measurements justify selecting DIRECT now.
AUGMENTED remains available explicitly for independent comparisons.
The default is asserted in the test suite. No further coverage-only
work is required before developing the semigroup primitives.


## 7. Logarithmic norms and dissipative semigroup bounds

### 2026-12-02 — Initial implementation

The existing log_norm implementation evaluates the infinity matrix
measure, using diagonal entries and off-diagonal magnitudes. Move its
unchanged template definition to matrix.hpp so it is available without
including the unguarded matrix.tpl.hpp implementation file.
Keep the existing explicit instantiation and mathematical contract.

The new public header matrix_semigroup.hpp provides:

- log_norm_1(A): reuse log_norm on the transpose.
- weighted_log_norm(A, weights): reuse log_norm on D^-1 A D,
  where D is a diagonal matrix of strictly positive finite point weights.
  The corresponding vector norm is ||D^-1 x||_inf. Preserve the diagonal
  explicitly, rather than evaluating an interval ratio w_i/w_i.
- log_norm_2_upper(A, refinement_steps=24): certified Euclidean measure
  upper bound for DP/MP interval matrices. The true quantity is the
  largest eigenvalue of the symmetric part S=(A+A^T)/2.
- semigroup_bound(mu, time): a validated upper bound for every t in
  a nonnegative time interval and every A satisfying the supplied
  measure bound.
- semigroup_integral_bound(mu, time): a validated upper bound for
  the convolution kernel integral over [0,h] for every h in time.

For mu_2, begin with a Gershgorin upper bound on S, then seek a
smaller certified upper bound b by testing positive definiteness of
b I-S. Reuse the existing interval LDL^T elimination: its core is
generalized to a dense symmetric interval argument, retaining the DP
public function as a wrapper. MP uses the same outward arithmetic.
Every successful positive-definiteness test proves lambda_max(S)<b
for every represented matrix. An inconclusive test must never
decrease the certified upper endpoint. The lower search endpoint
is only a trial-search parameter, not a claimed certified lower
spectral bound. Return the initial Gershgorin bound if refinement
does not improve it. No eigenvector certificate is required, and
the iteration budget is not an accuracy guarantee.

The weighted and 1-norm operations reuse the existing generic
log_norm contract. For approximate arithmetic the result is a
numerical measure, not a certificate. Euclidean refinement and
semigroup primitives intentionally expose validated upper bounds,
not approximate eigenvalue estimates.

If mu is a certified bound in a fixed induced norm, then

    ||exp(t A)|| <= exp(t mu), t >= 0.

For an uncertain t, evaluating the interval exponential with the
entire nonnegative time interval is important for negative mu:
the maximum can occur at the lower time endpoint. For the integral
the horizon dependence is monotone regardless of mu, so choose the
upper horizon H. If mu=0, return H. Otherwise the exact scalar upper
comparison integral is

    J(H,mu) = (exp(H mu)-1)/mu.

For |H mu| <= 1/2 use the convex trapezoidal upper bound
H*(1+exp(H mu))/2, avoiding cancellation when mu tends to zero.
Its excess relative to H is O((H mu)^2), and it is an upper bound
by convexity of exp. For mu<0 also take the minimum with H and
-1/mu, both computed with outward arithmetic. In particular,
a dissipative bound stays finite as H increases, independent of
the large magnitude of the fast eigenvalues. The trapezoidal path
is deliberately a bound rather than a full-precision scalar phi_1
evaluation. The routines require finite input measure and finite
nonnegative horizon intervals at the same precision; an output
may be infinite when a growth estimate overflows.

Norms must remain consistent: the nonlinear Lipschitz bound in
an exponential Picard contraction argument must use the same
weighted or Euclidean norm as the semigroup estimate. A stable
spectral abscissa alone does not imply a negative infinity or
Euclidean measure for a nonnormal matrix. Weighted infinity norms
can exploit diagonal similarity; automatic choice of weights,
block norms and full Lyapunov metrics remain future work.

References: G. Dahlquist, Stability and Error Bounds in the
Numerical Integration of Ordinary Differential Equations (1959);
G. H. Golub and C. F. Van Loan, Matrix Computations, 4th ed. (2013).
The algorithms and proofs are documented in Doxygen.

Tests cover row and column measures, a weighted contraction
certificate for a stable nonnormal triangular matrix, Euclidean
Gershgorin refinement and skew-symmetric matrices, a symmetric
interval family, uncertain horizon, neutral dynamics, growth,
strong dissipation and near-zero rate at DP and MP80. No coverage
threshold optimization is attempted. No local compilation or
test execution has been performed by the assistant.


### 2026-12-02 — Correct analytic Euclidean measure test

The logarithmic-norm test failed at refined.raw() > lower_reference.lower_raw().
For the symmetric part [[-2,2],[2,-3]], the largest eigenvalue is
(-5+sqrt(17))/2 = approximately -0.4384471871911697. The old supposed
lower endpoint -7/16 = -0.4375 is actually above this value. This is
an erroneous test reference, not evidence of an LDL^T or enclosure
failure. Use exact dyadic brackets -449/1024 and -7/16 instead.
Indeed, 2111^2 = 4456321 < 17*512^2 = 4456448, and 33^2 = 1089 >
17*8^2 = 1088, proving the brackets by squaring positive shifted
endpoints. The new lower reference is below the true eigenvalue and
the upper reference is tighter than the previous -2/5. Keep the
refinement accuracy check, all other assertions and the implementation
unchanged. CI after this correction remains to be verified.


### 2026-12-02 — Python matrix-function and semigroup API parity

The corrected analytic semigroup test in 8a58513 passed Ubuntu,
macOS, Windows and Sanitizers; Coverage was still running when
inspected. Register the new Python API in a separate
matrix_functions_submodule.cpp after the matrix and spectral types.

Expose the four scalar-prefixed MatrixExponential and
MatrixPhiFunctions solver/result pairs, MatrixExponentialStatus and
MatrixPhiFunctionsMethod, and overloads of log_norm, log_norm_1,
weighted_log_norm, log_norm_2_upper, semigroup_bound and
semigroup_integral_bound. The constructor without a method delegates
to the C++ default rather than duplicating that policy in Python.
Return optional results as None on failure, matrices and lists of
matrices at their native precision, and preserve the validated
one-sided upper-bound type for Euclidean and semigroup estimates.
Weights are raw point vectors in the corresponding precision.

Python tests exercise both paradigms and precisions, both phi
algorithms, exact nilpotent analytic references, unsupported
dimension/None, the default method, weighted contraction, Euclidean
refinement and uncertain-time semigroup bounds. These are API parity
tests with coarse numerical checks; the C++ validated tests and
mathematical proof obligations remain authoritative. No new
numerical algorithm or formatting/coverage policy change is intended.
Compilation and execution of these new bindings remain to be verified.


### 2026-12-02 — Python raw-vector construction correction

The macOS Python suite passed the two matrix-function cases and the
DP logarithmic-norm case. The MP logarithmic-norm case failed before
invoking weighted_log_norm: FloatMPVector does not expose a
(list, precision) constructor. The existing bindings do expose
(size, precision), element assignment, and FloatMP construction
from an exact scalar and precision. Construct the raw weight vector
using these supported operations, preserving the exact weights (4,1)
and the requested precision in both DP and MP. Reuse this vector for
both approximate and validated measures and the semigroup test.
This corrects the test setup, not the numerical algorithm or expected
results. A broader raw-vector constructor API change is outside the
scope of this correction. CI after this change remains to be verified.
