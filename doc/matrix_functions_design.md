# Matrix functions and dissipative semigroup bounds

## Scope and design principles

Matrix functions and semigroup estimates are Algebra-layer primitives for
validated stiff integration and other numerical algorithms. They are
independent of Geometry, Function, Integration, Evolution and specific
dynamical systems. The [spectral infrastructure](eigen_decomposition_design.md)
can discover useful coordinates and spectral clusters, but the matrix
functions must also work for singular, defective and nonnormal matrices
without an eigenbasis.

The three complementary operations are the matrix exponential, the entire
matrix phi functions, and induced logarithmic-norm/semigroup bounds.
Approximate arithmetic and outward-rounded validated arithmetic share
mathematical identities but have distinct result guarantees.

## Matrix exponential: `matrix_exponential.hpp`

### Public interface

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

### Stiffness and limitations

Large interval families and nonnormal matrices can yield substantial
dependency widening during squaring, or an inconclusive outcome.
Separate fast/slow blocks, a verified change of basis and bounds
exploiting dissipativity can improve such cases. An approximate Schur
form cannot be used as if it were an exact factorization: a candidate
change of basis must be certified invertible, and the transformed
matrix/residual must be enclosed rigorously.

The backend encloses the complete matrix exponential at a fixed matrix
argument. It does not construct a time-parameterized validated flow patch,
integrate a nonlinear residual, or support hybrid events.

## Matrix phi functions: `matrix_phi_functions.hpp`

### Public interface

The public class MatrixPhiFunctions<P, PR>(precision) accepts a square
matrix A and an unsigned maximum_order p. Its result has the existing
MatrixExponentialStatus and optional vector of matrices indexed from 0
through p. ValidatedTag encloses each phi_k for every coherent input
matrix; correlations between the returned matrices are not represented.

For all k >= 0,

    phi_k(A) = sum_(j>=0) A^j / (j+k)!.

The solver constructor accepts `MatrixPhiFunctionsMethod::{DIRECT,AUGMENTED}`.
The default is `DIRECT`; `AUGMENTED` is an explicit independent reference.
Both methods return the same result contract, and order zero delegates
to MatrixExponential. The direct backend shares the exponential's
precision-aware finite, structural and norm helpers.

### Augmented-exponential reference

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

### Direct Taylor and doubling backend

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

### Method selection

DIRECT is the production default because it uses matrices of order n
rather than (p+1)n and shares Taylor powers across orders. The augmented
method is retained as a simpler independent reference, with a proof
inherited from the exponential enclosure. Historical comparative
measurements on diagonal, rotated stiff, Jordan and rotation workloads
at DP and MP128 found DIRECT faster in all 32 paired configurations
(about 1.34–33.16 times), with narrower reported highest-order DP
enclosures in all eight validated cases. These measurements lack full
hardware/build metadata and are not a general guarantee of performance
or enclosure width. Width diagnostics subtract endpoints with upward
rounding at native precision before conversion to double; converting
the endpoints separately can mask nonzero widths through cancellation.
Even the corrected display can underflow in double.

Neither method divides by A; the recurrence
`A^(-1)(phi_(k-1)(A)-I/(k-1)!)` is not a general algorithm because
A can be singular. Interval dependency, nonnormality, very large order
and precision remain limitations.

## Logarithmic norms and dissipative semigroup bounds: `matrix_semigroup.hpp`

### Public interface and norm conventions

The generic `log_norm` in `matrix.hpp` computes the induced infinity
matrix measure from the diagonal and off-diagonal magnitudes. Its
definition is available in the header without including the unguarded
`matrix.tpl.hpp`.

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

### Certified Euclidean measure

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

### Semigroup and convolution estimates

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
block norms and full Lyapunov metrics are outside the implemented scope.

## Python interface

The Python bindings expose the four scalar-prefixed MatrixExponential and
MatrixPhiFunctions solver/result pairs, MatrixExponentialStatus and
MatrixPhiFunctionsMethod, and overloads of log_norm, log_norm_1,
weighted_log_norm, log_norm_2_upper, semigroup_bound and
semigroup_integral_bound. The constructor without a method delegates
to the C++ default rather than duplicating that policy.
Optional results map to None; matrices and lists retain their native
precision. Euclidean and semigroup estimates preserve the validated
one-sided upper-bound type. Weights are raw point vectors in the
corresponding precision. Registration is in the separate
`python/bindings/matrix_functions_submodule.cpp` translation unit.

## Alternatives and design trade-offs

| Alternative | Decision and rationale |
| --- | --- |
| Require spectral diagonalization or validated Schur for matrix functions | Rejected as a general prerequisite: singular and defective matrices must be supported. |
| Padé scaling and squaring | Not implemented: the Taylor method provides a simple, explicit outward-rounded tail certificate without rational matrix solves. This is not a claim that Taylor is universally faster. |
| Recover phi functions by inversion of A | Rejected: singular matrices, including conservation directions and clock variables, are valid inputs. |
| Use only the augmented exponential for phi functions | Retained as a reference, not the production default; direct Taylor/doubling avoids the enlarged dense matrices. |
| Infer dissipativity from the spectral abscissa | Rejected: nonnormal matrices may exhibit transient growth in the chosen norm. Use a certified induced logarithmic measure. |
| Compute a complete eigenbasis to bound the Euclidean measure | Unnecessary: Gershgorin followed by verified positive-definiteness refinement supplies a sufficient upper bound without eigenvectors. |
| Evaluate (exp(H mu)-1)/mu directly near zero | Avoided because of cancellation. Use a convex trapezoidal upper bound; it is deliberately not a full-precision scalar phi_1 evaluation. |
| Use the upper time endpoint for every semigroup estimate | Incorrect for a negative measure and uncertain time; the maximum exponential can occur at the lower time endpoint. The convolution integral, unlike the exponential, is monotone in its horizon. |

## Verification principles

The C++ test targets `test_matrix_exponential`, `test_matrix_phi_functions`
and `test_matrix_semigroup` cover DP and MP, analytic nilpotent, defective,
rotation, diagonal and stiff references, interval-family enclosures,
uncertain times, weighted contraction and Euclidean refinement.
The phi tests compare both backends; overlap is a consistency check,
not an independent proof of inclusion. Width checks compare upward-rounded
endpoint differences at native precision. The Python matrix-function tests
exercise API parity, optional results, both methods and precisions, and
the semigroup bounds. Separate C++ benchmarks measure end-to-end execution
and widths; timings and CI results are not mathematical contracts.

## References

- N. J. Higham, *Functions of Matrices: Theory and Computation*, SIAM,
  2008, Chapter 10. https://doi.org/10.1137/1.9780898717778
- N. J. Higham, "The Scaling and Squaring Method for the Matrix
  Exponential Revisited", SIAM Journal on Matrix Analysis and
  Applications 26(4), 1179–1193, 2005.
  https://doi.org/10.1137/04061101X
- A. H. Al-Mohy and N. J. Higham, "Computing the Action of the Matrix
  Exponential, with an Application to Exponential Integrators", SIAM
  Journal on Scientific Computing 33(2), 488–511 (2011).
  https://doi.org/10.1137/100788860
- M. Hochbruck and A. Ostermann, "Exponential integrators", Acta Numerica
  19, 209–286 (2010). https://doi.org/10.1017/S0962492910000048
- G. Dahlquist, *Stability and Error Bounds in the Numerical Integration
  of Ordinary Differential Equations* (1959).
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (2013).
