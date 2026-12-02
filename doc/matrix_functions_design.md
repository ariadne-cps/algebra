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
