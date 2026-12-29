# Chebyshev and Bernstein polynomial design journal

## 2026-12-13 — A0 baseline, zero arithmetic and structural degree

Reference: algebra/main 15cab6a305677bdcd502e5949b15af3a4515ec16.
Ubuntu, macOS, Windows, Coverage, Sanitizers and Format all passed on that
reference. Function's tested Taylor contract baseline is c4591a3; no
Function dependency pin is changed here. The outstanding individual
physical Taylor variant probe diagnostics do not block independent
polynomial arithmetic work in Algebra.

### Scope and representation

The existing univariate Chebyshev polynomial uses a sorted expansion in
T_k; its multivariate counterpart uses an expansion in tensor products
of T_k. Both are normalized to the unit interval/box for norm bounds,
but evaluation can also be performed outside the box. Polynomial
operations do not carry the separate uniform function-model remainder.
Keep both public classes and existing coefficient representations; use
the monomial Polynomial API as a semantic reference, not a required
storage hierarchy. Extract shared implementation only when justified
by concrete use. No new public concepts are necessary for this step.

Static inventory: the current implementation has constants, coordinates,
basis construction, elementary arithmetic, integer powers, evaluation
and coefficient-magnitude sum bounds. Univariate generator construction
and read-only indexing already exist. Multivariate coefficient access,
construction from general coefficients, conversion between bases,
calculus, substitution/restriction, and validated range APIs remain to
be audited/implemented. Explicit library instantiations and existing
tests cover approximate DP and MP; validated coefficient support is
not established by the generic class declaration alone.

### Zero and degree

The empty expansion already denotes zero in evaluation and addition.
Univariate degree() and polynomial multiplication accessed back()
without an empty check. Return degree zero for an empty expansion,
matching Polynomial<I,X>::degree(), and short-circuit multiplication
when either expansion is empty. The result retains the same minimum
operand precision rule used by ordinary multiplication. Add the
multivariate degree() query as maximum total basis degree over stored
terms (zero when empty), without assuming the expansion is ordered by
total degree. This is a structural degree: cancellation or explicitly
stored zero coefficients can retain structural terms; no canonical
zero normalization or exact mathematical degree is promised here.

Two new cases (approximate DP and MP128) exercise empty degree, constant
and nonconstant degree, both multiplication orders, empty times empty,
squaring, additive identity, precision and zero evaluation/norm.
The multivariate scenario checks a tensor product T_3(x) T_2(y) of
total degree five, a sum of degrees three and two, zero products and
retained argument dimension. Existing test assertions remain intact.

No gitlink, binding, workflow or Function API changes. This increment
does not establish validated arithmetic, polynomial range bounds or
model-level functionality. CI pending; no local compilation or format
application performed.

## 2026-12-13 — Native coefficient construction and access

Reference 5f9640a172a2a454c2f240d50eed05617218a9a0 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers. Format failed (maintainer-managed).
Both new zero/degree cases have passed. No Function dependency is repinned.

Add explicit constructors accepting native Expansion<UniIndex,X> and
Expansion<MultiIndex,X> values by const reference. The constructors copy
and sort their input (ascending univariate, reverse lexicographic multivariate)
and reject repeated indices instead of implicitly choosing an interpretation
for them. This preserves the ordered unique-term invariant required by the
existing merge arithmetic. Empty expansions and explicitly stored zeros
remain valid; structural degree/count are not canonical nonzero counts.

Add read-only expansion() and number_of_terms() for both classes, an explicit
set_coefficient operation, multivariate const coefficient lookup and a
multi-index tensor-product basis factory. Univariate indexing checks that
the requested index is representable by DegreeType. Multivariate lookup
and mutation reject wrong-dimensional indices. Mutations copy potentially
aliased coefficients/indices before insertion, preserve order and replace
an existing coefficient instead of duplicating it. No mutable expansion is
exposed. Existing constructors and operators retain their signatures.

Two additional cases (approximate DP and MP128) exercise unsorted native
input, missing coefficients, insertion out of order, replacement, copying
from a coefficient of the same polynomial, addition after edits, round-trip
through the read-only expansion, independent analytic values, unchanged
source expansions, duplicate rejection and dimension checks. These are
native polynomial contracts, not uniform-remainder model operations.
No new concept, workflow, binding or gitlink changes. CI pending.

## 2026-12-13 — Scalar dispatch and basis-index preconditions

Complete the Nul and Hlf operations already advertised by
DispatchAlgebraOperations for both native Chebyshev polynomial classes.
Zero preserves precision and, for the tensor-product polynomial, argument
dimension; it has an empty expansion. Halving acts coefficientwise and
preserves the input structure and characteristics. Do not change the generic
dispatch or scalar division algorithm. This is native polynomial arithmetic,
not model remainder propagation.

Require representable DegreeType indices in the two SizeType-based basis
factories before narrowing; check the coordinate index in the multivariate
factory. This is a local factory invariant, not a comprehensive overflow
policy. Products and total-degree accumulation still require separate
arithmetic overflow analysis before claiming support at extreme degrees.

Two additional cases (approximate DP and MP128) exercise scalar operations
in both operand orders, in-place operations, halving and zero, empty scalar
arithmetic, source independence, precision, argument dimension, invalid
coordinates and (when SizeType is wider than DegreeType) narrowing rejection.
The analytic test points are dyadic. No existing assertions, bindings,
concepts, workflow configuration or dependency pins are changed.

## 2026-12-13 — Structural degree safety

Reference 1118f935e31855d5b56e0926f8863a7f384b2054: macOS, Coverage and
Sanitizers passed; Ubuntu six jobs passed and two GCC x86 jobs failed in
Linux dependency setup before compilation. Infrastructure failures are
non-blocking per maintainer direction; they are not reported as passing
jobs. Format remains maintainer-managed. Windows status is tracked separately.

DegreeType is uint16_t. Protect the univariate generator from counter wrap
at the maximum degree by iterating with SizeType. In univariate multiplication
check the sum of stored degrees before allocation and perform buffer-size and
index arithmetic in SizeType, including the final +1. Preserve the existing
dense workspace, zero short circuit, and structural semantics.

For multivariate Chebyshev polynomials require every stored tensor index to
have representable total degree. Check construction from expansion, tensor
basis construction, coefficient mutation and degree queries using bounded
accumulation in SizeType. Check the all-sum total degree of each nonzero term
pair before generating product branches; this also bounds each component
sum. This local invariant intentionally rejects structurally unrepresentable
terms instead of returning a wrapped degree or silently corrupting arithmetic.
No global MultiIndex or DegreeType change. Explicitly stored zero terms
remain structural; univariate multiplication checks their structural degree,
while the existing multivariate product skips exactly zero products.

Add DP/MP128 boundary scenarios covering overflow of a univariate sum,
multivariate component/total degrees, valid maximum degree, constant and
zero multiplication, constructor and setter rejection, and no mutation after
rejection. Add a DP maximum-degree generator case with a prompt wrap guard.
The tests inspect coefficients rather than evaluating large-degree series.
No existing assertion, binding, workflow, concept or dependency pin changed.
CI pending; no local compilation or apply-format.

## 2026-12-13 — A1 validated coefficient arithmetic

A0 reference 1681e6ec6a35e8878bf1d9bd971cb9254494fa23 passed Ubuntu,
macOS, Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All nine new approximate Chebyshev cases passed, including the boundary
cases. The two previous GCC x86 dependency setup failures are no longer
present at this baseline. A0 is complete within its basic arithmetic scope.

Explicitly instantiate both univariate and multivariate Chebyshev polynomial
classes for FloatDPBounds and FloatMPBounds in the library, in addition to
the existing approximate types. This follows the monomial polynomial's
coefficient paradigm rather than introducing a separate model hierarchy.
The Bounds coefficients denote independently uncertain real coefficients;
there is no arbitrary uniform function remainder at the Algebra level.
No change to the existing arithmetic algorithms in this increment.

Two new DP/MP128 cases exercise non-singleton coefficients [2,3] and
[-1,1], native expansion construction and coefficient replacement, exact
dyadic point evaluation, coefficient magnitude bounds, zero, halving,
addition, negation, scaling, basis-product identities and non-dyadic scalar
division followed by multiplication. In particular a coefficient containing
zero must not be discarded. Independently derived endpoint tests check both
inclusion directions for the natural interval evaluation of the resulting
polynomial. Products can lose dependencies between coefficients generated
from the same source; check inclusion of the tighter analytic value set as
well as the expected wider interval evaluation. These are not claims of
optimal interval polynomial range or exact family equality after arithmetic.

The new registrations and explicit instantiations need CI verification.
Mixed coefficient/argument types, certified range over a box, conversions,
calculus, restriction and Python parity are still open A1 work. No binding,
workflow, gitlink, public concept or pre-existing assertion changes; no local
compilation or apply-format.

## 2026-12-13 — Mixed coefficient/argument evaluation

Reference b5af47d4fd9de705a52b0d716f5a07e500f83628 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All eleven new Chebyshev cases, including Bounds DP/MP128, are verified.

For univariate evaluation keep the recurrence in ArithmeticType<X,Y>,
including the doubled argument. A raw floating argument need not be
closed under multiplication; doubling must not require narrowing a Bounds
result back to the raw argument type. For the multivariate class add a
mixed-type free evaluate overload returning ArithmeticType<X,Y>. Preserve
the existing native operator() and evaluate signatures and route native and
mixed calls through a common tensor-product recurrence, caching promoted
basis values in a header-local detail namespace. No conversion of validated
coefficients to midpoints is introduced. This is native interval evaluation,
not a claim of sharp range on a box. The existing arithmetic result type
convention governs the supported numeric combinations and paradigms.

Two additional cases for Bounds coefficients with raw same-precision
arguments (DP, MP128) check result type, singleton arguments, native versus
mixed results, non-singleton native boxes, zero, constant, zero-dimensional
vector input, mismatched argument dimension and precision. Independent
analytic endpoints: p([1/4,1/2]) via the recurrence is [-17/8,1/2];
q([1/4,1/2],-1/4) is [3/4,69/32]. Both inclusion directions are tested.
No claim is made for all cross-precision or mixed-paradigm combinations;
these need separate evidence. No binding, dependency pin, workflow or
public concept changes. Existing assertions retained; CI pending.

## 2026-12-13 — Certified normalized Chebyshev range

Reference a34ed68cb8b02d095dd7bec92c5ce942ad575c69 passed Ubuntu,
macOS, Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All thirteen newly registered Chebyshev cases passed.

For both native Chebyshev polynomial classes, add member and free range()
restricted to FloatBounds coefficients (DP/MP). On [-1,1]^n each tensor
basis product has absolute value at most one. For coefficient intervals
C_alpha the enclosure is C_0 + [-rho,rho], where rho is the sum of
magnitudes of all nonconstant coefficients. Accumulate rho in MagType<X>
using outward-rounded upper-bound operations, then construct the symmetric
Bounds interval from its upper endpoint and add the constant using validated
arithmetic. The zero expansion has range [0,0]; an uncertain constant retains
its coefficient interval. No certification is advertised for approximate
coefficients. The algorithm is linear in stored terms for fixed dimension.
It is not a sharp extrema algorithm and is only certified on the normalized
unit domain, not outside it. There is no uniform model remainder here.
The existing sup_norm magnitude sum is retained and its wording clarified.

Two new DP/MP128 cases check shifted uncertain constants, non-singleton
coefficients including zero, explicitly stored zero terms, signed and halved
polynomials, tensor bases, zero-dimensional constants, exact point inclusion,
precision and a non-dyadic coefficient (1/3) with independently constructed
outward-rounded rational endpoints. Compare the certified bound for T_4
against the strictly wider natural interval recurrence on [-1,1]; no claim
that the coefficient bound always dominates interval evaluation is made.
No existing assertions, public concepts, dependency pins, bindings or
workflows changed. CI pending; no local compilation or apply-format.

## 2026-12-13 — Univariate basis conversion

Reference 22e7b2cd5764860c25508d82ec8acf60e3e927aa passed Ubuntu,
macOS, Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All fifteen newly registered Chebyshev cases passed.

Add explicit named UnivariateChebyshevPolynomial<X>::from_monomial(p)
and to_monomial() operations returning the corresponding basis at the
same coefficient type and precision. No implicit interpretation of a raw
Expansion as coefficients in a different basis. From monomials, accumulate
source terms by degree (including repeated indices) and form the powers
x^k using x*T_0=T_1 and x*T_j=(T_{j-1}+T_{j+1})/2 for j>0. To monomials,
form T_0, T_1 and T_{k+1}=2*x*T_k-T_{k-1} as monomial coefficient arrays.
Use coefficient arithmetic throughout, wide loop indices, and omit only
coefficients exactly represented as zero. Emit ascending Chebyshev indices
and descending monomial indices, consistent with the existing kernels.
Both algorithms use O(d^2) arithmetic and O(d) temporary storage for
maximum degree d; not optimized for very high sparse degrees. Conversion
with approximate coefficients is not certified. With Bounds coefficients
it encloses the converted family but may lose correlations, including on
round trips; large degrees and cancellation can widen intervals greatly.
No function-model uniform remainder is introduced.

Four additional cases (approximate/validated DP and MP128) check zero,
constants, T_4 and x^4 analytically, round trips, unsorted and repeated
monomial terms, odd-degree terms, independent evaluations and precision.
Validated cases additionally test non-singleton coefficients, a widened
round trip, pointwise inclusion and outward rounding for a non-dyadic
coefficient. Existing assertions retained. Tensor conversion, calculus,
affine restriction, and Python binding parity remain separate increments.
No dependency pin, workflow, concept or binding changes; CI pending.

## 2026-12-13 — Tensor-product basis conversion

Reference 2f61b40d79c03b1343f78c0e615d5a1e658030bd passed Ubuntu,
macOS, Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All nineteen newly registered Chebyshev cases passed.

Add MultivariateChebyshevPolynomial<X>::from_monomial(p) and to_monomial()
with the same coefficient paradigm and precision as the source. A common
internal tensor conversion kernel reuses the already tested univariate
conversion of each distinct nonzero component degree, caching its sparse
factor for the duration of the call. Distribute tensor products only over
active coordinates and accumulate contributions in reverse lexicographic
order using a sparse map; no dense multidimensional coefficient grid.
Handle zero-dimensional constants and empty expansions. Accumulate repeated
monomial indices rather than silently dropping contributions. Omit only
represented exact zeros. Reject unrepresentable source total degrees before
expanding; each output index has component degrees bounded by the input.
No global changes to monomial polynomial arithmetic or representation.

The conversion factors are obtained with coefficient arithmetic, preserving
validated inclusion for Bounds and not claiming certification for Approximation.
Correlations among output coefficients can be lost. Cost depends on the
number of expanded tensor contributions and distinct degrees; even a sparse
input can generate many output terms. Recursion depth is the number of active
coordinates. No claim of efficient arbitrary high-degree conversion.

Four additional approximate/validated DP/MP128 cases check analytic
coefficients of T_2(x)T_3(y) and x^2*y^3, exact round trips where representable,
empty and zero-dimensional polynomials, source independence, repeated and
unsorted terms, existing merge arithmetic, precision, degree overflow rejection,
independent pointwise enclosure inclusion for uncertain coefficients and
outward rounding for 1/3. No previous test is modified. Calculus, affine
restriction, sweeping and Python bindings remain open. No gitlink, workflow,
public concept or binding changes; CI pending, no local compilation or format.

## 2026-12-13 — Native polynomial calculus

Reference a1532d28a553bdbf365ddcc746f755461c074c7f passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All twenty-three newly registered Chebyshev cases passed.

Add in-place differentiate and antidifferentiate and free derivative and
antiderivative for both Chebyshev polynomial classes. Univariate coordinate
is zero by default; multivariate calculus requires a valid coordinate.
The monomial Polynomial convention is used for the integration constant:
the primitive is zero when the integrated coordinate is zero. This is not
in general equivalent to setting the constant Chebyshev coefficient to zero.
Apply native identities T_n' = n U_(n-1), with U expanded into T terms
(coefficient 2n except n for T_0), and integral T_n =
T_(n+1)/(2(n+1)) - T_(n-1)/(2(n-1)) for n>=2, with special cases T_0 and T_1.
Add the anchoring constant for odd degrees directly in coefficient arithmetic.
Reuse shared one-dimensional kernels for each selected tensor coordinate;
accumulate ordered sparse terms and discard only represented exact zeros.
No monomial conversion. Construct the result before replacing the input;
reject integration that would exceed representable total degree. Other tensor
coordinates, precision and dimension are retained. For Bounds, coefficient
arithmetic encloses the differentiated/integrated polynomial family, but the
anchored primitive's interval evaluation at zero may be wider than [0,0]
because of dependency loss. No claim about differentiating arbitrary uniform
function-model remainders follows from these polynomial operations.

Four additional approximate/validated DP/MP128 cases check analytic
coefficients, zero and constants, anchoring, inverse differentiation,
in-place operations, both tensor derivative coordinates, dimension and
precision, invalid coordinates and integration overflow without mutation.
Validated cases additionally check non-singleton coefficients, coefficient
inclusion on inverse calculus, anchor inclusion and non-dyadic weights.
No existing assertions, gitlinks, workflows, concepts or bindings modified.
CI pending; no local compilation or apply-format.

## 2026-12-13 — Native univariate outer composition

Reference 6ad0839fd56f8825f5455685ee7b0a5500d1fbe9 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All twenty-seven newly registered Chebyshev cases passed.

Add free compose(p,q) overloads for a univariate Chebyshev outer polynomial
and either a univariate or tensor-product Chebyshev inner polynomial of the
same coefficient type. A shared internal kernel evaluates T_k(q) through
T_0=1, T_1=q, T_(k+1)=2q*T_k-T_(k-1) using native polynomial arithmetic.
Accumulate the scaled outer terms in ascending degree order, skipping only
represented exact zeros. Stop at the last required degree; no extraneous
final multiplication. Use the existing minimum operand precision convention
and explicit coefficient conversion at the working precision. Preserve the
inner argument dimension, including zero-dimensional constants. Existing
product checks reject unrepresentable degrees; do not convert to monomials.
The recurrence can be expensive at high degree and may retain structural
zero terms in univariate intermediates. Bounds arithmetic encloses the
composition but may lose correlations, particularly with uncertain inner
coefficients; no sharpness or arbitrary mixed-precision guarantee is claimed.

Four additional approximate/validated DP/MP128 cases check affine and
nonlinear substitution, T_3(T_2)=T_6, tensor output, independent analytic
coefficients and evaluations, zero and constants, dimension, precision,
zero-dimensional inputs and degree overflow. Validated cases additionally
check uncertain outer and inner coefficients, exact dyadic interval
expectations and pointwise inclusion. Multivariate outer composition,
restriction, truncation/sweeping and bindings remain subsequent work.
No existing assertions, gitlinks, workflows, concepts or bindings modified.
CI pending; no local compilation or apply-format.

## 2026-12-13 — Native tensor outer composition

Reference 56c8e7ebb94cd88f0d3ceceaa5e2784fa2231f89 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All thirty-one newly registered Chebyshev cases passed.

Complete scalar outer composition with a tensor-product outer polynomial
and a Vector of univariate or tensor-product Chebyshev inner polynomials.
Add characteristics() to both classes to support homogeneous Vector storage
and construction of a compatible zero even when the vector is empty. The
vector carries the inner argument space and precision, including for a
zero-dimensional outer polynomial. Check vector length against outer
argument dimension before evaluation. For each nonzero outer coefficient,
form its product of active T_k(q_i) factors using the verified univariate
composition recurrence, caching each distinct coordinate/degree pair for
the duration of a call. Skip constant factors; accumulate using native
Chebyshev arithmetic at minimum operand precision, with existing degree
checks. No monomial conversion or new generic public concept. The cache
may consume substantial memory for high degrees and dense compositions;
no claim of optimal complexity or enclosure tightness. Bounds arithmetic
can lose dependencies among intermediate polynomial coefficients.

Four additional approximate/validated DP/MP128 cases check analytic
coefficients, both output spaces, changed argument dimension, independent
point evaluations, zero and constant outer/inner polynomials, empty inner
vectors with explicit characteristics, zero-dimensional output, precision,
source independence, wrong vector length and degree overflow. Validated
cases check independently derived interval coefficients and evaluations,
including uncertainty in the outer and inner polynomial. No existing tests
modified. Restriction, truncation/sweeping, and Python parity remain open.
No gitlink, workflow or binding changes; CI pending, no local compilation
or apply-format.

## 2026-12-14 — Native diagonal affine restriction

Reference c7e9b3357d82424fa58fcec43152c61d35124afe passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All thirty-five newly registered Chebyshev cases passed.

Add member and free affine_restrict(p, offset, scale) operations. The
meaning is the polynomial pullback p(offset+scale*t), coordinatewise for
tensor polynomials. Construct the affine coordinate polynomials directly
in the native basis and reuse the tested composition kernels. Use minimum
operand precision, explicit numeric conversion, and retain argument dimension
including zero-dimensional constants. Check both vector lengths. Negative
scales reverse orientation; zero scales collapse coordinates without reducing
dimension. The polynomial pullback is defined even for an image outside the
unit domain; it is a subdomain restriction only when the image is contained
in that domain. No implicit claim that a function-model remainder remains
valid outside its original domain. A future model restriction must verify
containment separately. Bounds arithmetic can lose coefficient correlations.
No monomial conversion or new generic hierarchy; performance not benchmarked.

Fix a related existing invariant violation in multivariate scalar addition:
reverse lexicographic order puts the zero multi-index last, not first.
Use the last term or append the constant, rather than prepend it. This
prevents duplicate constants after subsequent merge operations.

Four additional approximate/validated DP/MP128 cases exercise analytic
coefficients, anisotropic maps, identity, reversal, degenerate coordinates,
left/right half intervals, zero and constants, dimension and precision,
source independence, wrong vector lengths and polynomial extension outside
the unit domain. Test scalar shifts followed by merge and repeated shift
with direct coefficient count and order checks. Bounds cases check analytic
interval coefficients, pointwise inclusion and an uncertain affine offset.
No previous assertions, gitlinks, workflows, concepts or bindings modified.
CI pending; no local compilation or apply-format.

## 2026-12-14 — Native Chebyshev degree and magnitude filtering

Reference 8eaa0272e3009588e737c15b3892ce80919e308d passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All thirty-nine newly registered Chebyshev cases passed.

Add in-place truncate(max_degree) and sweep(cutoff) to both polynomial
classes. Truncation uses basis degree (total degree for the tensor basis);
sweeping removes every coefficient with magnitude at most the stored cutoff,
including constants. The cutoff is a per-term threshold, not a total error
budget. Both return the sum of removed coefficient magnitudes at polynomial
precision, using the existing MagType arithmetic. For Bounds, the directed
sum is an upper bound on the uniform contribution of removed terms because
all basis products have absolute value at most one on the unit box. For
Approximation it is a numerical estimate, not a validated error. For uncertain
coefficients the whole magnitude is used, not a midpoint. No claim outside
the unit box or about derivative error. The caller of a future validated model
must add the certified contribution to its previous remainder outwardly.
The retained coefficients are copied without arithmetic, preserving native
order, precision and argument dimension, including empty and zero-dimensional
polynomials. No centralisation or conversion to monomials is involved.

Four additional DP/MP128 approximate/validated test registrations cover
inclusive thresholds, negative and uncertain coefficients, constants, total
degree versus coordinate degree, explicit zero terms, repeated calls, empty
results, retained terms, precision, dimension and independence of copies.
Validated cases compare independently expected removed magnitudes, pointwise
inclusion of the original in the retained polynomial plus the remainder,
and outward rounding for a non-dyadic coefficient sum. No existing tests,
bindings, workflows, concepts or gitlinks changed. CI pending; no local
compilation or apply-format.

## 2026-12-14 — Python native Chebyshev operations and validated variants

At preparation, a04966e00c9322f94e6e7e93907ab04c929fed8d passed the complete
Ubuntu workflow; other functional workflows were still running. All new
C++ simplification cases passed on that Ubuntu workflow. Final cross-platform
status remains to be acquired separately.

Register Bounds DP/MP alongside the existing Approximation DP/MP univariate
and tensor polynomial classes. Add the template-name lookup without changing
existing concrete class names. Export native coefficient mutation and copying,
precision, structural degree and term count, calculus, diagonal affine pullback,
truncate and sweep (in place, returning the discarded magnitude), and validated
range only for Bounds. Use native MagType as cutoff and result; a compatible
positive cutoff is obtainable from the supremum norm of a constant polynomial.
No approximation is advertised as certified. The tensor class also exports
native expansion construction and a detached expansion copy, the multi-index
basis overload, and conversion to/from the existing monomial polynomial class.
No raw mutable view of the internal expansion is exposed. Univariate monomial
and expansion classes are not yet bound; their native conversions, composition
(including tensor inner vectors), mixed evaluation and residual Python API
inventory remain for subsequent increments.

Four parameterized native-operation tests exercise exact analytic values and
coefficient semantics on both representations, DP/MP and both paradigms,
including range availability, calculus, pullback, independent copies, native
sweep/truncate, tensor conversion and detached expansion. Two validated tests
add uncertain coefficient range and discarded remainder inclusion. These six
new pytest registrations do not replace the existing three tests. No C++
production or test changes, workflow, concept or gitlink changes. New Python
CI pending; no local compilation or apply-format.

## 2026-12-14 — Export validated univariate expansion specialisations

The Python binding commit c224d5b8aec5449eea35dad752abae0c5899f11c failed
macOS and Ubuntu Release tutorial import. The maintainer supplied the macOS
missing symbol for the move constructor of Expansion<UniIndex, FloatDPBounds>.
The expansion.cpp explicit-instantiation inventory contains univariate
Approximation DP/MP but neither Bounds DP nor Bounds MP. The Chebyshev
implementation and existing Chebyshev C++ tests include expansion.tpl.hpp;
this can hide a missing library instantiation through incidental emission of
symbols. Python registers copy construction and return-by-value paths from
public declarations only, exposing the missing symbol in an optimised build.
Add both validated univariate Expansion explicit class instantiations to the
existing implementation translation unit; retain the same public APIs and all
Python variants. No workaround in the tutorial or reduction of test coverage.

Register a separate C++ linkage test using only public headers, not template
implementation headers. DP/MP128 cases exercise native expansion and polynomial
copy/move construction and assignment, uncertain coefficients, independent
mutation and exact point evaluation. The standalone executable is intended to
expose missing symbols even if the existing implementation-inclusive tests
pass. CI pending; no local compilation or apply-format.

Baseline c224d5b: all four Ubuntu Debug jobs, Coverage and Sanitizers passed;
all four Ubuntu Release jobs failed at Check Python algebra tutorial. macOS
workflow failed and both Windows Debug jobs failed in Build Debug tests and
bindings; Windows Release passed. Format failed (maintainer-managed). The
Windows Debug diagnostics are not available through the connector; the missing
symbol is confirmed by the supplied macOS log only. Do not claim that this
change resolves the earlier Windows Debug failures without evidence.

## 2026-12-14 — Avoid shadowing the global rounding tag in a test

The maintainer supplied the Windows MSVC Debug diagnostic for the existing
validated Chebyshev simplification test: C4459, local variable rounded hides
Ariadne::rounded (numeric/rounding.hpp), promoted to C2220 by /WX. Rename
only that local polynomial and its four uses to roundoff_polynomial. Preserve
both rational coefficients, the truncation, the exact 4/3 reference and all
assertions and test registrations. This is a compilation fix, not a change
to the rounding algorithm or acceptance criteria. The diagnostic explains
the Windows failure in this test, first introduced in a04966e; it does not
establish that no other Windows failures remain.

At inspection of 75868b5, macOS, Coverage and Sanitizers passed (including
the public-header linkage tests); Windows failed, Ubuntu was in progress,
and Format failed (maintainer-managed). The supplied macOS import failure
is no longer observed in that workflow. New CI pending; no local build,
apply-format, production, binding, workflow or gitlink changes.

## 2026-12-14 — Python scalar outer composition and mixed evaluation

Baseline c14fc4e: Ubuntu, macOS, Windows and Sanitizers passed; Coverage
was still running at preparation, Format failed (maintainer-managed).
The Windows Debug shadowing regression is resolved on both architectures.

Expose the four native scalar outer composition overloads in Python for
all four coefficient specialisations. Tensor outer composition uses typed
vectors of univariate or tensor Chebyshev polynomials, with a size and a
prototype as in C++. Empty vectors retain target precision and dimension.
Bind only the vector operations needed for composition; do not instantiate
unrelated vector arithmetic or dot products. Element reads return copies;
assignment checks compatible precision and, for tensor polynomials, argument
dimension. Native composition still checks outer/inner arity. Expose the
existing validated mixed evaluate overloads with Float DP/MP scalar or
vector arguments; no implicit downgrade to approximation. No production
C++ changes and no additional numerical algorithm.

Four parametrised Python tests check all composition combinations, analytic
coefficients and point values, independent vector element copies, dimension
changes, empty vectors and invalid arity/index/dimension. Two validated
mixed evaluation cases check analytic interval results with raw Float inputs.
Univariate monomial/expansion bindings remain open. No existing tests,
workflows or gitlinks changed; CI pending, no local build or apply-format.

## 2026-12-14 — Python univariate basis conversion and native expansions

Reference 732c3da29a09e37a7bb009bb5e3a487a76f556d5 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
The preceding c14fc4e also completed all five functional workflows successfully.

Expose the four univariate expansion specialisations (concrete names with
UnivariateExpansion suffix) and the monomial UnivariatePolynomial classes
with template-name lookup, construction, independent coefficient access and
mutation, precision, degree/term count, detached expansion, and native
evaluation. These monomial bindings are the conversion-facing subset, not
an audit of all monomial polynomial operations. Expose both native Chebyshev
conversion directions and construction from/independent copy of an expansion.
Expansion indices acquire their basis meaning from the receiving polynomial;
copying Chebyshev coefficients into a monomial polynomial is not a conversion.
Do not change existing multivariate binding names or expose mutable storage.
Explicitly instantiate the four univariate reverse-lexicographic sorted
expansions in expansion.cpp for library linkage of monomial construction.
No numerical algorithm changed.

Four additional Python parameterisations check analytic coefficients in both
bases, point evaluation, empty polynomials, detached expansions, construction
and round trip. Two validated cases check independent expected interval
modes and inclusion under conversion and round trip (dependency loss allowed).
Four new cases in the public-header linkage test exercise conversion, monomial
construction from native expansion and library evaluation for DP/MP and both
paradigms. No existing assertions weakened, no workflow or gitlink changes;
CI pending, no local compilation or apply-format. The A1 final API inventory
and verification remain open.

## 2026-12-14 — Complete Chebyshev Python arithmetic and construction surface

Reference 3983f17f52bee6065dd56aa19ccc9c7c142d170e passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed).
All previous conversion and linkage tests are included in this baseline.

The API audit found native graded arithmetic missing from define_algebra's
Python registrations: nul, pos, neg, hlf, sqr, nonnegative integer pow and
true in-place operations. Expose these directly through existing C++
operations for both representations and all four coefficient types, with
no reciprocal or negative-power polynomial operation. Also expose the
zero coefficient, create_constant and the generic Number<P> constant factory
with explicit precision. Expose the existing univariate coefficient-generator
constructor through a synchronous Python callable, preserving explicit zeros
and propagating callback exceptions. No new numerical kernel or mutable
expansion view is introduced. characteristics is a C++ construction protocol;
Python has precision and argument_size separately. The C++ univariate-only
operator== is not promoted to a new cross-representation equality contract.
The monomial binding remains conversion-facing, not a complete monomial audit.

Four additional Python cases exercise these operations for approximate and
validated DP/MP128, including analytic powers, zero/constant construction,
true in-place aliasing, independent sources, tensor dimension, the generator
and failure propagation. No previous test changes, production algorithm,
workflow or gitlink changes. No local build or apply-format. The A1 closure
gate remains pending CI; it concerns polynomial representations, not models.

Architecture direction approved by the maintainer: Monomial, Chebyshev and
Bernstein are bases in Algebra; TaylorModel, ChebyshevModel and BernsteinModel
are families in Function. Reuse static model contracts and shared helpers,
then generalise ScaledFunctionPatch<M> and its vector counterpart and reuse
the existing dynamic FunctionModel interfaces and factories. No premature
public PolynomialModel hierarchy or mandatory Taylor API migration.

## 2026-12-14 — A1 closure and initial univariate Bernstein representation

Reference 1b7ab2cda5950c4afe68bce95dd689f39e37ba69 passed Ubuntu
(49346093086), macOS (49346093036), Windows (49346093011), Coverage
(49346092991) and Sanitizers (49346092985). Format failed (49346092927,
maintainer-managed). A1 is closed at this reference: 43 added Chebyshev
C++ cases, six public-header linkage cases and 22 added Python cases
verified by functional CI. This is polynomial-representation parity within
the audited scope, not polynomial-model parity or arbitrary mixed types.

Start A2 on [0,1]. Unlike a sparse monomial or Chebyshev expansion, a
Bernstein coefficient is meaningful only together with the representation
degree n. Store all n+1 coefficients densely; zero and constant polynomials
may have arbitrary representation degree. No empty polynomial convention.
Degree reports representation degree, not the mathematical degree after
cancellation. Check degree and allocation cardinality before constructing
storage; no binomial coefficients are formed. Keep the public representation
concrete and independent of Function and the other polynomial bases.

Implement zero, constant, coordinate and basis construction, checked native
coefficient access/mutation, precision, and de Casteljau evaluation with
minimum operand precision. The recurrence is polynomial evaluation even
outside [0,1]; the convex-hull range proof applies only on the unit interval.
For Bounds use min of all lower endpoints and max of all upper endpoints,
justified by nonnegative basis functions and partition of unity. This is a
certified enclosure, not exact extrema. Approximation has no certified range
API. Interval point evaluation can lose dependencies. No sampled test is
used as a certificate. No model remainder or centralisation is introduced.

Explicit library instantiations DP/MP approximate/validated and public-header
consumer test, CMake registration and umbrella header. Four new test cases
cover analytic values, endpoints, partition of unity, representation degree,
zero and constants, checked indices, degree limits, independent copies,
interval coefficient hull and analytic uncertain evaluation. Degree elevation,
subdivision, conversion, arithmetic, calculus, mixed evaluation and Python
remain open, followed by tensor Bernstein A3. No existing tests, gitlinks,
workflows or algorithms changed. No local build or apply-format; CI pending.

## 2026-12-14 — Native Bernstein degree elevation and subdivision

Reference bbe7c0f5bdcd2f97031c49207f46f7df639f3083 passed Ubuntu
(49348459351), macOS (49348459313), Windows (49348459482), Coverage
(49348459347) and Sanitizers (49348459302); Format failed (49348459422,
maintainer-managed). All four initial Bernstein cases verified.

Add nonmutating elevate_degree(target_degree), with a mandatory target at
least the source representation degree. Iteratively elevate one degree using
convex weights i/(n+1) and (n+1-i)/(n+1), evaluated separately in the native
coefficient type; preserve endpoints, precision and the source. Check target
cardinality using the existing constructor. Bounds coefficients enclose the
exact coefficients, including non-dyadic weights; finite precision can widen
the convex hull, so monotonic numerical tightening is not promised.

Add subdivide(split) returning two independently stored same-degree children
representing p(split*s) and p(split+(1-split)*s) on [0,1]. Use the two edges
of the de Casteljau triangle, with minimum operand precision. Reject split
points outside [0,1]; for Bounds require the entire split interval inside
[0,1] and enclose coefficients for each possible split. Endpoints and degree
zero are valid; interval coefficients can lose dependencies. No generic
range claim outside [0,1]. This is a prerequisite for native arithmetic,
range tightening and certified degree reduction, not yet a reduction algorithm.

Four additional public-header test registrations DP/MP approximate/validated
verify analytic coefficients, both pullbacks, zero and constant elevation,
identity, degree/precision/source preservation, endpoint and invalid splits,
non-dyadic outward elevation, uncertain coefficients and split intervals,
and tightening [−1,1] to [0,1] for the two children of (2t−1)^2 at t=1/2.
The mathematical certificate is the convex hull of each child, not samples.
No previous test, binding, workflow or gitlink changes. No local compilation
or apply-format; CI pending.

## 2026-12-14 — Native Bernstein additive and scalar arithmetic

Reference 37c20e66dfae00f216c0ee458d45a2e7641d0771 passed Ubuntu
(49359424082), macOS (49359424187), Windows (49359424310), Coverage
(49359424229) and Sanitizers (49359424059); Format failed (49359424279,
maintainer-managed). All eight initial Bernstein cases verified by functional
CI. The ambiguous update_ref was recovered by reading main, not repeating it.

Implement native addition and subtraction by elevating both operands to the
maximum representation degree at their source precision and combining at the
minimum precision. Scalar addition and subtraction shift every coefficient,
using partition of unity; scalar multiplication and division scale every
coefficient at minimum precision. Reject a zero divisor or a Bounds divisor
containing zero at the working precision, before mutating the source. Preserve
representation degree even for zero and cancellation. Provide unary signs,
nul/pos/neg/hlf, symmetric scalar addition, subtraction and multiplication,
and in-place operations that replace the value with the computed result (so
precision and degree can change). No conversion through monomials or Chebyshev.
Bounds arithmetic encloses the exact coefficients, not a correlation-preserving
representation of uncertain parameters. No polynomial reciprocal or division.
Polynomial products and powers will be introduced in a separate increment.

Four additional public-header registrations check analytic coefficients and
values, both operand orders, mixed degrees and precisions, cancellation,
scalar and unary operations, in-place aliasing, independent sources, invalid
divisors and uncertain coefficient arithmetic. No previous test, workflow,
gitlink or binding changes. No local compilation or apply-format; CI pending.

## 2026-12-14 — Native Bernstein products and nonnegative integer powers

Reference 5ccd26077a6826e6274979ef78f5febed994fced passed Ubuntu
(49373082663), macOS (49373082662), Windows (49373082975), Coverage
(49373082686) and Sanitizers (49373082739); Format failed (49373082591,
maintainer-managed). All twelve Bernstein registrations verified by
functional CI.

Add native product at the sum of representation degrees using
C(m,i)*C(n,j)/C(m+n,i+j) as the exact Bernstein weight. Build three
binomial rows with arbitrary-precision Integer and exact quotients,
form a Rational for each pair, then convert the weight at the minimum
operand precision. Bounds encloses each exact weight and accumulation;
approximate coefficients are not a certificate. No fixed-width binomial
arithmetic, no floating-point overflow of binomial rows and no conversion
through monomials. The pairwise algorithm is a correctness-first baseline;
benchmark its allocation and rational-arithmetic cost before optimization.
Check degree sum and cardinality before allocation. Degree-zero products
reuse the scalar operation; zero products retain the sum of representation
degrees. Add self-alias-safe in-place product, sqr, and nonnegative powers
by repeated squaring, checking final representation degree before work.
Power zero is the degree-zero identity, including zero to power zero.
No polynomial reciprocal or division. Repeated uncertain factors need not
retain correlation; the interval result is a conservative enclosure.

Four additional public-header registrations DP/MP approximate/validated
check analytic basis coefficients, native degree sums, zero and constant
products, non-dyadic weights, uncertain products, mixed MP precision,
self-aliasing, powers and rejection of overflowing degree. The degree-80
basis product exercises a binomial denominator exceeding 64 bits and
compares its single nonzero coefficient with an independent exact rational.
No prior test, workflow, gitlink or binding changes. No local build or
apply-format; CI pending. Next: native calculus and basis conversions.

## 2026-12-15 — Native univariate Bernstein calculus

Reference fe50963dcdad8dc582c913fd85a30d63cec3c333 passed Ubuntu
(49377328449), macOS (49377328505), Windows (49377328606), Coverage
(49377328369) and Sanitizers (49377328478); Format failed (49377328623,
maintainer-managed). All sixteen Bernstein registrations verified by
functional CI.

Add mutating differentiate and antidifferentiate and nonmutating derivative
and antiderivative, accepting only coordinate zero. In degree n the derivative
uses n*(b[i+1]-b[i]) in degree n-1 (degree-zero input yields degree-zero zero).
The primitive uses c[0]=0 and c[i+1]=c[i]+b[i]/(n+1) in degree n+1.
The anchor is u=0, the left endpoint of the Bernstein reference interval,
not a privileged expansion centre. Both operations preserve precision and
use linear-time native coefficient recurrences. Check degree and cardinality
before integration; preserve the source on precondition failure. Bounds
arithmetic encloses the coefficient operations, with dependency loss for
uncertain coefficients; no differentiation of a uniform model remainder.
Four additional DP/MP approximate/validated public-header cases exercise
analytic coefficients and values, both calculus identities, degree-zero and
elevated constants, zero, in-place aliasing, independent sources, invalid
coordinates, uncertain coefficients and non-dyadic outward integration.
No previous assertions, gitlinks, workflows or bindings changed. No local
build or apply-format; CI pending. Next: native basis conversions.

## 2026-12-15 — Native univariate Bernstein/monomial basis conversion

Reference 5b8f2f38bc0cb499841e508e95530fc9705fe1a3 passed Ubuntu
(49421844869), macOS (49421844939), Windows (49421844861), Coverage
(49421844846) and Sanitizers (49421844951); Format failed (49421844935,
maintainer-managed). All twenty Bernstein registrations verified by
functional CI.

Add from_monomial(p), from_monomial(p, target_degree), and to_monomial().
The coordinate remains u, with no affine rescaling or centralisation.
The default Bernstein representation degree is the source stored degree
(or zero for an empty expansion); an explicit degree must be at least that
large. Convert with b[i] = sum_{k<=i} a[k]*C(i,k)/C(n,k) and
 a[k] = C(n,k)*sum_{i<=k} (-1)^(k-i)*C(k,i)*b[i], using exact Integer
binomial rows and Rational weights before conversion to coefficient type.
Reuse the native product binomial helper. Skip exact zero inputs, preserve
precision, and append nonzero monomials in descending index order for Horner
evaluation. Dense Bernstein zero converts to an empty monomial expansion;
exact cancellation may reduce monomial degree. Bounds conversion encloses
the transformed coefficients but may lose correlations and widen strongly,
especially in the inverse transform; approximate conversion is not certified.
The direct triangular transform is a correctness-first baseline, quadratic
in coefficient count for dense input (excluding big-integer bit complexity).
No claim of numerical conditioning or optimal runtime at high degrees.

Four additional public-header DP/MP approximate/validated cases check
analytic coefficients in both directions, evaluation in the same coordinate,
explicit degree elevation, zero and constants, source independence, rejection
of invalid degree and cardinality, exact binomial weights beyond 64 bits,
non-dyadic weights, uncertain coefficients and interval round-trip inclusion.
No previous assertions, gitlinks, workflows or bindings changed. No local
build or apply-format; CI pending. Next: native composition and affine pullback.

## 2026-12-15 — Native univariate Bernstein composition and affine pullback

Reference 1470784306ade8edda268b87b3cfc13a28dfe008 passed Ubuntu
(49501698497), macOS (49501698463), Coverage (49501698553) and Sanitizers
(49501698476). Windows (49501698457) passed;
Format failed (49501698531, maintainer-managed). All 24 Bernstein cases
are verified on the completed functional workflows.

Add member and free compose(p,q) using the de Casteljau recurrence in the
native polynomial algebra. Start from degree-zero outer control coefficients;
combine adjacent entries as (1-q)*left + q*right. Each level grows the
representation degree by deg(q); the final degree is deg(p)*deg(q),
including dense zeros and elevated constants. Check degree and cardinality
before constructing intermediates. Degree-zero inputs use the scalar paths.
Convert all inputs at minimum operand precision. The affine pullback
uses the degree-one argument with control coefficients offset and
 offset+scale. Preserve the outer degree even when scale is zero. Negative
scale, degenerate maps and polynomial extension outside [0,1] are allowed;
only images contained in [0,1] are subinterval restrictions. Model remainder
validity requires a separate containment proof. Bounds enclose the exact
coefficient operations but dependencies in the recurrence may be lost.
No monomial conversion or centralisation. This is a correctness-first
algorithm with potentially expensive repeated native products and storage;
benchmark before optimization. No claim of optimal complexity or tightness.

Four additional public-header DP/MP approximate/validated registrations
check nonlinear composition, analytic affine coefficients, subdivision
agreement, identity/reversal/collapse/extension, degree-zero inputs,
dense zeros, overflow where the degree type permits a small test,
source independence, minimum precision, uncertain inputs and non-dyadic
weights. No previous assertions, gitlinks, workflows or bindings changed.
No local build or apply-format; CI pending. Next: certified degree reduction.

## 2026-12-15 — GCC portability of Bernstein composition overflow test

Reference b380b102516821a1126b21ab764782f7acea5305 passed macOS
(49505290469), Windows (49505290514) and Sanitizers (49505290478).
Ubuntu (49505290439) failed in GCC 13 Debug builds on x86 and arm;
all six other Ubuntu jobs passed. Coverage (49505290473) failed in
its GCC 13 Ubuntu job, with macOS coverage passing. Format failed
(49505290510, maintainer-managed). The connector cannot retrieve the
full compiler logs; exact remote diagnostics remain unconfirmed.

The pinned Utility typedef declares DegreeType as std::uint16_t. GCC
14.2 locally reproduces -Werror=type-limits for the newly added condition
numeric_limits<DegreeType>::max() <= 65535u with this type; GCC diagnoses
the comparison as always true. Comparing numeric_limits<DegreeType>::digits
with 16 instead preserves exactly the intended unsigned degree-width gate
and passes the same isolated compiler check. Replace only this condition.
The high-degree polynomial, square inner polynomial and overflow exception
assertion are unchanged. This is a targeted compiler-portability correction,
not a confirmed diagnosis of every remote failure. No production code,
previous assertions, bindings, workflows or gitlinks changed. No full local
build or apply-format. CI pending; defer degree reduction until verification.

## 2026-12-15 — Native univariate Bernstein degree reduction and residual bound

Reference 95e961210dfd5a81e65d05faaf63ff5456b60b4c passed Ubuntu
(49506325605), macOS (49506325119), Windows (49506325023), Coverage
(49506325019) and Sanitizers (49506325367); Format failed (49506325117,
maintainer-managed). All 28 Bernstein registrations verified by functional CI.

Add nonmutating reduce_degree(target_degree), returning a lower-degree
candidate and the magnitude bound of its residual. Reject target degrees
above the source; an unchanged degree returns an independent copy and zero
perturbation, retaining the same coefficient family. Invert elevation one
step at a time from both endpoints, stopping each recurrence at the middle;
average the two candidates at a shared middle index, and average endpoints
for degree one to zero. This is a candidate construction, not a guarantee of
optimal approximation, exact reduction, or numerical stability at large
magnitudes or degrees. It uses no conversion to monomials or expansion
centre. Certify the result separately by elevating the final candidate to
the original degree and subtracting from the original in Bounds arithmetic.
The largest residual coefficient magnitude bounds the uniform absolute error
on [0,1] by partition of unity. The new sup_norm member and free function
compute the maximum coefficient magnitude, not their sum. For genuine degree
reduction, interval subtraction gives an enclosure even without retaining
coefficient correlations; it can overestimate the necessary remainder.
Approximation returns a numerical estimate only. No derivative-error or
outside-domain certificate; a future model must add the certified residual
outwardly to its previous remainder. No implicit error budget or acceptance
policy is imposed. Repeated inverse/elevation steps cost quadratic time in
the source degree in the worst case; benchmark quality and cost separately.

Four additional DP/MP approximate/validated public-header cases exercise
exact inverse elevation, unchanged degree, nonzero residuals, degree-zero
and dense constants/zeros, multiple steps, the two middle recurrences,
invalid degree, precision, independent copies, native norm semantics,
uncertain coefficients, analytic residual bounds and non-dyadic rounding.
Point checks supplement, rather than establish, the mathematical certificate.
No previous assertions, workflows, bindings or gitlinks changed. No local
build or apply-format; CI pending. Next: native coefficient sweeping and
mixed evaluation, then Python parity.

## 2026-12-15 — Native univariate Bernstein coefficient sweeping

Reference 2cfb85ff34d96fe1270d356937cb6bdb49530fbe passed Ubuntu
(49540953470), macOS (49540953471), Windows (49540953357), Coverage
(49540953538) and Sanitizers (49540953380); Format failed (49540953524,
maintainer-managed). All 32 Bernstein registrations verified by functional CI.

Add in-place sweep(cutoff), using the stored nonnegative cutoff and whole
coefficient magnitudes. Set eligible coefficients to zero, including endpoints
and degree-zero constants, without dropping any dense coefficient slots or
changing representation degree or precision. Return the maximum discarded
magnitude (zero if none). The residual has exactly the discarded control
coefficients and zero elsewhere; nonnegative basis functions and partition
of unity give the uniform error bound on [0,1]. Unlike Chebyshev sweeping,
no sum of discarded magnitudes is necessary. For Bounds the magnitudes
are outward upper bounds; for Approximation the result is an estimate.
Unchanged coefficients need not be subtracted as independent intervals;
this avoids artificial residuals caused by dependency loss. No implicit
degree reduction, centralisation, derivative-error guarantee or outside-box
certificate. A future model must accumulate the certified magnitude into
its remainder with outward arithmetic. Dense sweeping is linear in degree
and does not reduce allocation size or the cost of the current de Casteljau
kernel; a separate degree-reduction policy is needed for that goal.

Four additional DP/MP approximate/validated public-header registrations
check inclusive cutoff, maximum rather than sum, signs, endpoints, repeated
and zero cutoff, all coefficients discarded, dense degree and precision,
source independence, constants, whole uncertain magnitudes, analytic
residual hull and pointwise inclusion, and non-dyadic outward magnitude.
No previous assertions, bindings, workflows or gitlinks changed. No local
build or apply-format; CI pending. Next: mixed evaluation and Python parity.

## 2026-12-15 — Native univariate Bernstein mixed arithmetic evaluation

Reference bcb83975c5f347da9ade8f2215699f4870740261 passed Ubuntu
(49543642676), macOS (49543642619), Windows (49543642707), Coverage
(49543642649) and Sanitizers (49543642566); Format failed (49543642780,
maintainer-managed). All 36 Bernstein registrations verified by functional CI.

Align the free evaluate(p,y) interface with the existing Chebyshev template:
ArithmeticType<X,Y> determines the result type. Reuse a single native de
Casteljau recurrence for homogeneous and heterogeneous evaluations. For
floating operands of the same precision family with Bounds or Approximation
result, convert to the result type before converting to the minimum working
precision. In particular a raw Float becomes an exact Bounds singleton at
its original precision, then is rounded outward at working precision.
Mixed approximate and validated operands follow the arithmetic promotion
rules: an approximate result is not a certificate. Other compatible types
use their own arithmetic and lift constants into the promoted space; no
claim of exhaustive arbitrary-type or cross-DP/MP support. No new public
concept, basis conversion or centralisation. The native operator() retains
its signature and same-type numerical path. Polynomial evaluation outside
[0,1] does not certify a function-model remainder there. Interval dependency
loss remains possible. Taylor's existing model evaluation adds a remainder
in its validated path; polynomial evaluation alone does not.

Four additional DP/MP approximate/validated public-header registrations
check raw and native argument parity, analytic values, endpoints, extension,
zeros, constants, uncertain coefficients, outward non-dyadic evaluation,
minimum MP precision in both operand directions, outward conversion of a
high-precision raw argument, and approximate/validated mixed result types
and values. No existing assertions, bindings, workflows or gitlinks changed.
The earlier raw-only draft 6c19546916d28e624abf329c096b5d2f958dd258 was not
published on main; replace its proposal before publication rather than add
a corrective commit. No local full build or apply-format; CI pending.
Next: Python parity and A2 closure audit.

## 2026-12-15 — Native univariate Bernstein Python bindings

Reference f88026470e9f15e4a0873d727816902aa7ccb864 passed Ubuntu
(49548604407), macOS (49548604604), Windows (49548604609), Coverage
(49548604455) and Sanitizers (49548604597); Format failed (49548604886,
maintainer-managed). All 40 Bernstein C++ registrations verified by functional CI.

Expose the four DP/MP approximate/validated univariate Bernstein classes,
concrete names and template lookup, dense construction, copy and coefficient
access, native basis conversions, degree elevation and reduction, subdivision,
composition, affine pullback, calculus, sweeping, norm and Bounds-only range.
Reduction returns (candidate, error); subdivision returns two independent
polynomials. Explicitly bind the existing arithmetic and true in-place
operators, including reverse scalar operators and nonnegative powers. No
polynomial division, equality, streaming, or new representation protocol is
invented to use an unrelated generic binding helper. The free evaluate
function exposes native, raw and opposite-paradigm arguments in the same
precision family, with result types delegated to C++ promotion. No arbitrary
cross-DP/MP or universal dynamic type promotion is asserted. Coefficient
reads return copies; out-of-range nonnegative Python indices raise IndexError.
No mutable storage view. No new numerical algorithm or C++ production changes.

Four parameterized native Python cases cover all four specialisations,
analytic evaluation, promotion, dense degree, arithmetic, aliasing, calculus,
conversion, subdivision, composition, simplification, source independence,
range availability and rejected operations. Two validated cases check
uncertain raw evaluation, interval hull and inclusion after reduction and
sweeping. All previous tests retained. No gitlink, workflow or format changes;
no local build or apply-format. CI pending. Final A2 closure audit follows
successful Python verification.

## 2026-12-15 — A2 closure and initial native Bernstein tensor representation

Reference de31c38ed0a374e1c8ea838e045128368a8f5ae0 passed Ubuntu
(49575837144), macOS (49575837230), Windows (49575837022), Coverage
(49575837081) and Sanitizers (49575836941); Format failed (49575836970,
maintainer-managed). A2 closes at this reference: forty Bernstein C++
registrations and six new Python registrations verified by functional CI.
The univariate API covers native construction, evaluation, norm/range,
elevation, subdivision, arithmetic, calculus, monomial conversions,
composition, restriction, reduction and sweeping; Python exposes this
surface for all four coefficient specialisations. Chebyshev conversion
can use the verified monomial paths in the same coordinate, with affine
coordinate pullback when domains differ; no dedicated direct transform
or arbitrary mixed-type guarantee is claimed. This is polynomial parity
within A2 scope, not polynomial-model parity.

Start A3 with MultivariateBernsteinPolynomial<X> on [0,1]^n. A MultiIndex
stores explicit anisotropic representation degrees d; total degree is the
sum of d, not a minimal mathematical degree. The product of (d_i+1) is
checked against vector max_size before coefficient allocation; each extent
and the total degree are checked before arithmetic overflow. The layout
has coordinate zero varying fastest; checked indices map to a mixed-radix
offset. Degree-zero axes contribute one slot and a zero-dimensional box
contains one coefficient. Zero/constant construction never removes slots.
Coordinate construction has degree one only on the chosen axis. Basis
construction rejects invalid dimension/index before allocating coefficients.
Expose degree vector, total and coordinate degrees, dense cardinality,
precision and independent coefficient access/mutation.

Evaluate by successive contiguous de Casteljau fibre reductions with
compaction in the same scratch array. Extract the existing univariate
recurrence as a shared internal helper, with no change to its arithmetic.
The working precision is the minimum of the coefficient and homogeneous
argument precisions, including an empty argument's prototype. Extrapolation
is polynomial evaluation only. The coefficient hull and maximum magnitude
bound the range and norm on the unit box by tensor partition of unity.
Bounds are certified; approximate norms are estimates only. No model
remainder or centralisation. The dense tensor is a correctness-first
baseline: storage is exponential for growing dimension at fixed positive
axis degrees. No artificial memory budget or fallback representation;
ordinary allocation failure remains possible even for representable sizes.
Mixed arguments, fibre elevation/subdivision, arithmetic, conversions,
calculus, simplification and Python follow in separate increments.

Four additional DP/MP approximate/validated public-header registrations
check anisotropic degree, dense indexing, basis products and partition
of unity, independent analytic values, corners, inactive axes, zero and
constants, zero-dimensional box, copies, hull, uncertain coefficients,
interval arguments, working MP precision, invalid indices/dimension and
cardinality/total-degree overflow. No previous test, workflow, binding or
gitlink changes. No local build or apply-format; CI pending.

## 2026-12-15 — Native tensor Bernstein degree elevation and subdivision

Reference f738526948dc22d95c6a0013f6d1e0302ae93d5f passed Ubuntu
(49578936257), macOS (49578936117), Windows (49578936058), Coverage
(49578936022) and Sanitizers (49578936241); Format failed (49578935977,
maintainer-managed). All four initial tensor C++ registrations verified.

Add elevate_degree(axis,target) and elevate_degree(target_multidegree)
with componentwise nondecreasing degrees, and subdivide(axis,split)
returning two independent tensor pullbacks of unchanged multidegree.
The selected axis is represented by strided fibres; gather each at source
precision, apply the existing univariate transform and scatter to the
matching output fibre. This preserves the other axes, including degree-zero
axes. Reuse checked cardinality for the full target shape before any
intermediate elevation; axis bounds, degree limits and split containment
are checked before allocating the output. Elevation preserves precision;
subdivision uses minimum source/split precision, including inactive axes.
The zero-dimensional tensor permits only the unchanged multidegree and
has no subdivision axis. Bounds enclose transformed coefficients, including
uncertain splits entirely contained in [0,1]; no correlation preservation
or tightness guarantee. No centralisation or conversion to monomials.
The two children are polynomial pullbacks, not function models with
independently reduced remainders. Fibre copies and dense output allocation
are a correctness-first baseline; optimize only after measurement.

Four additional DP/MP approximate/validated public-header registrations
check strided and contiguous fibres, analytic coefficients and pullbacks,
multidegree elevation, inactive axes, zero-dimensional tensors, boundaries,
copy independence, invalid targets/axes/splits, overflowing total degree,
uncertain coefficients/splits, non-dyadic outward elevation and MP working
precision. No prior tests, bindings, workflows or gitlinks changed. No local
full build or apply-format; CI pending. Next: generic mixed tensor evaluation.

## 2026-12-15 — Native tensor Bernstein mixed arithmetic evaluation

Reference 04e7e94e593658ef8c2fd2cda4ee7b823641c9b0 passed Ubuntu
(49584053039), macOS (49584053069), Windows (49584053086), Coverage
(49584053170) and Sanitizers (49584053016); Format failed (49584053282,
maintainer-managed). All eight tensor C++ registrations verified.

Add evaluate(p,Vector<Y>) returning ArithmeticType<X,Y>, consistent with
univariate Bernstein and Chebyshev. Route the existing homogeneous operator
and the new overload through one tensor reduction kernel using the shared
native de Casteljau fibre helper. Keep dimension checks, inactive-axis
skipping and in-place compaction. For same-family floating operands promote
before conversion to minimum working precision; a raw Float becomes an
exact Bounds singleton at its original precision and is rounded outward
when lowering precision. Approximate/validated combinations follow the
numeric arithmetic promotion rules and approximate results are not
certificates. Use the vector's prototype even at dimension zero. The
generic fallback lifts coefficients into the argument arithmetic space;
no exhaustive arbitrary-type or cross-DP/MP support is asserted. No
centralisation, monomial conversion or change to the homogeneous API.

Four additional DP/MP approximate/validated public-header registrations
check anisotropic raw values, inactive axes, extrapolation, zero tensors,
empty vector prototypes, dimension rejection, uncertain coefficients,
opposite-paradigm result types, non-dyadic enclosure and mixed MP precision
in both directions, including outward conversion of a high-precision raw
point. No existing test, binding, workflow or gitlink changes. No local
build or apply-format; CI pending. Next: native tensor arithmetic.

## 2026-12-15 — Native tensor Bernstein additive and scalar arithmetic

Reference 09a6dc21103e21812c6614edeaccd771adfea1ad passed Ubuntu
(49608747090), macOS (49608746832), Coverage (49608746791) and Sanitizers
(49608746909) and Windows (49608747088); Format failed
(49608747085, maintainer-managed). All twelve tensor C++ registrations verified.

Add tensor sum and difference at the componentwise maximum multidegree.
Check dimension and target cardinality before elevation; elevate each
operand at its source precision, then combine at minimum working precision.
Scalar shifts use partition of unity and therefore modify every dense
coefficient; scaling and division also preserve the complete multidegree.
Validate the divisor after conversion to working precision (Bounds must
exclude zero). Add unary operations, reverse scalar operations and in-place
operators through independent results, including self-aliasing. Preserve
dense degree after cancellation, and support zero-dimensional tensors.
No polynomial multiplication or power in this increment. Bounds arithmetic
encloses the coefficient operations, potentially losing dependencies;
Approximation remains approximate. No centralisation or conversion to
monomials. The existing per-axis elevation is reused; temporary dense
copies are a baseline rather than a performance claim.

Four additional DP/MP approximate/validated public-header registrations
check anisotropic common degree, analytic coefficients and values,
cancellation, all scalar and unary operations, aliasing, source independence,
zero-dimensional arithmetic, invalid dimensions and zero divisors,
uncertain coefficients/scalars, outward division and MP working precision.
No previous assertions, bindings, workflows or gitlinks changed. No local
build or apply-format; CI pending. Next: native tensor products and powers.

## 2026-12-15 — Native tensor Bernstein products and powers

Reference 672703468bcbcef1b34b201ba7f611f984c769d6: Windows (49611436260) success; Format (49611436364) failure; macOS (49611436282) success; Coverage (49611436324) success; Sanitizers (49611436388) success; Ubuntu (49611436419) success.
All sixteen tensor C++ registrations verified. Format is maintainer-managed.

Add native product with componentwise sum of representation degrees.
Validate dimension, per-axis degree, total degree and result cardinality
before allocating coefficients. For a pair of source indices alpha, beta,
accumulate into alpha+beta with exact rational weight equal to the product
of C(m_k,alpha_k)*C(n_k,beta_k)/C(m_k+n_k,alpha_k+beta_k) over all axes.
Use existing arbitrary-precision binomial rows and form the full numerator
and denominator as Integers before converting the Rational once to the
coefficient type at minimum operand precision. Mixed-radix indexing uses
coordinate zero fastest. Degree-zero tensors use scalar scaling, including
dimension zero; dense zero products retain the sum shape. Bounds enclose
the product coefficients, without assuming correlation or exact cancellation.
Add in-place multiplication, sqr, pow and exponentiation by squaring;
preflight final multidegree/cardinality before intermediates, return unity
at all-zero degrees for exponent zero, and an independent copy for one.
No monomial conversion or centralisation. Direct pair convolution costs
O(dimension * N_left * N_right) index/weight operations, excluding growing
integer arithmetic costs, and allocates dense output plus binomial rows.
This is a correctness-first baseline, not a performance claim.

Four additional DP/MP approximate/validated public-header registrations
check disjoint and overlapping axes, analytic coefficients and values,
multiple nontrivial axis weights, exact binomials beyond machine integers,
dense cancellation/zero shape, degree-zero products, powers, self-aliasing,
invalid dimension, degree and cardinality overflow, uncertain coefficients,
outward non-dyadic weights and mixed MP precision. No existing assertions,
bindings, workflows or gitlinks changed. No local build or apply-format;
CI pending. Next: native tensor monomial conversions.

## 2026-12-15 — Native tensor Bernstein monomial basis conversion

Reference 991d54185e60717f376262c01ddb9be36651b598: macOS (49619264441) success; Coverage (49619264423) success; Windows (49619264369) success; Format (49619264300) failure; Ubuntu (49619264261) success; Sanitizers (49619264262) success.
All twenty tensor C++ registrations verified. Format is maintainer-managed.

Add bidirectional conversion in the same normalized coordinates, without
rescaling or centralisation. Infer source multidegree from componentwise
maxima of stored monomial indices (including explicit zero terms), or accept
a componentwise sufficient explicit target. Validate dimension, degree and
cardinality before allocation. Accumulate unsorted and duplicate sparse
terms into the dense coefficient buffer. Convert along each independent
axis using triangular transforms: monomial to Bernstein uses C(i,j)/C(n,j);
Bernstein to monomial uses (-1)^(i-j)*C(n,i)*C(i,j). Each axis weight is an
exact Rational formed from arbitrary-precision Integer binomial rows and
converted once at coefficient precision. The separable algorithm rounds
between axes rather than forming a single full tensor weight; Bounds
arithmetic encloses the intermediate and final coefficients, with possible
dependency widening on cancellation. Inactive axes are identity transforms.
Emit sparse monomial coefficients in descending dense-offset order, which
is descending reverse lexicographic order for coordinate zero fastest.
Omit only exact zeros. The reverse conversion need not retain redundant
Bernstein degrees; the explicit target permits a shape-preserving round trip.
Empty and zero-dimensional polynomials retain dimension and precision.
The separable transform takes O(N * sum_k(d_k+1)) coefficient operations
plus exact binomial generation, with a scratch tensor and row weights;
no full dense tensor transform matrix. Approximation is not a certificate.

Four additional DP/MP approximate/validated public-header registrations
check analytic coefficients and evaluation, duplicate and unsorted terms,
Horner ordering, anisotropic target and inactive axes, zero and constants,
zero-dimensional tensors, invalid dimensions/degrees and total overflow,
uncertain coefficients, cancellation and outward non-dyadic weights.
No previous assertions, bindings, workflows or gitlinks changed. No local
build or apply-format; CI pending. Next: tensor calculus by strided fibres.

## 2026-12-15 — Explicit power evaluation dependency in Bernstein tests

Reference b0a94d41b7f1f852f34daa3cdb09ad48ee29dc92 failed compilation
of test_bernstein_polynomial.cpp:1366 in all four tensor basis conversion
specialisations because power_evaluate was not declared. The maintainer
reported the Clang ARM64 coverage build diagnostic. Ubuntu (49622151205),
macOS (49622151204), Coverage (49622151198) and Sanitizers (49622151252)
reported failure; Windows (49622151145) was still in progress at inspection.
Format (49622151122) failed and remains maintainer-managed.

The definition is in algebra/evaluate.tpl.hpp, included indirectly in the
Chebyshev tests through chebyshev_polynomial.tpl.hpp. Include it directly in
the Bernstein test translation unit. Preserve both the independent explicit
power evaluation and the library Horner evaluation against the analytic
reference. Do not include bernstein_polynomial.tpl.hpp: the Bernstein
public-header/library-linkage coverage remains intact. No assertions,
production code, bindings, workflows or gitlinks changed. This fixes the
reported name-visibility issue only; execution of the four conversion
registrations remains to be verified by CI. No local build or apply-format.
Defer tensor calculus until the functional baseline passes.

## 2026-12-15 — Native tensor Bernstein partial calculus

Reference 3de4ea683ce929a44e9203fb1b9de9a86d4fa506: Windows (49623930110) success; Format (49623930093) failure; Ubuntu (49623930112) success; Coverage (49623930036) success; Sanitizers (49623930195) success; macOS (49623930033) success.
All twenty-four tensor C++ registrations verified; the missing test include regression is resolved. Format is maintainer-managed.

Add partial differentiation and zero-face-anchored partial integration
in normalized unit-box coordinates, using the existing native univariate
calculus on each strided fibre. Only the selected degree changes: derivative
lowers it by one (saturates at zero), primitive raises it by one. For a
degree-zero axis, the derivative is a dense zero of the original shape;
the primitive represents multiplication by that coordinate. The integration
constant vanishes on the entire selected zero face, not just at the origin.
Physical-coordinate scaling is a separate concern for function patches.
Preserve coefficient precision and all other representation degrees. Validate
axis, total degree and allocation cardinality before output construction;
zero-dimensional tensors have no calculus axis. Mutating operations replace
the source only after a complete result; free derivative/antiderivative
return independent values. Reuse fibre gather/scatter; no monomial conversion,
centralisation or model remainder differentiation. Bounds enclose operations
and may widen through dependencies; Approximation does not certify.

Four additional DP/MP approximate/validated public-header registrations
check analytic contiguous and strided coefficients and evaluations, mixed
partials, inactive axes, zero-face anchoring, inverse identities for exact
coefficients, in-place operations, independent source, precision, invalid
axes, zero-dimensional rejection, degree overflow, uncertain coefficients,
outward non-dyadic integration and inclusion after differentiation of an
interval primitive. No prior assertions, bindings, workflows or gitlinks
changed. No local build or apply-format; CI pending. Next: composition and
affine restriction.

## 2026-12-15 — Native Bernstein tensor composition and affine restriction

Reference 57a24579891a1f1c135110b5ecd67a520c48cfaf passed Ubuntu
(49627977070), macOS (49627977301), Windows (49627977677), Coverage
(49627977029) and Sanitizers (49627977119); Format failed (49627977439,
maintainer-managed). All twenty-eight tensor C++ registrations verified.

Add native composition of a tensor outer polynomial with a Vector of
univariate or tensor inner polynomials, and a univariate outer with a tensor
inner. Add degree-zero constructors and characteristics excluding mutable
representation degrees, to allow Ariadne Vector prototypes with variable
inner degrees (dimension and precision remain characteristics). Match
Chebyshev's composition surface without imposing a common hierarchy.
Lift univariate tensors directly, with no basis conversion. Preflight
result multidegree D_k=sum_i d_i*degree_k(q_i), total degree and cardinality;
use the vector prototype for result dimension and precision even for empty
substitution. Reduce outer fibres by polynomial-valued de Casteljau using
native product and sum, skipping inactive axes and compacting scratch.
Use minimum precision across operands. No centralisation or model remainder.
Affine pullback u_i=a_i+b_i*s_i is separable: preserve multidegree, including
collapsed axes, and apply the existing univariate pullback independently
to strided fibres. Reversal and extrapolation are polynomial operations;
no certificate for a function model outside its valid domain. Bounds
arithmetic encloses coefficients with possible dependency widening.
Polynomial-valued de Casteljau is correctness-first and can be costly;
preflight bounds representability, not physical memory availability.

Four additional DP/MP approximate/validated public-header registrations
check different input/output dimensions, shared and independent axes,
univariate/tensor composition in both directions, analytic values and
coefficients, zero and constant shape, empty prototypes, affine identity,
reversal, collapse, extrapolation, invalid shapes, degree overflow,
uncertain inner coefficients, non-dyadic weights and MP working precision.
No previous assertions, bindings, workflows or gitlinks changed. No local
build or apply-format; CI pending. Next: certified reduction and sweeping.

## 2026-12-15 — Certified Bernstein tensor degree reduction

Reference 8e2ebfb9137bbb5172e03705ae716cc6376ef22d passed Ubuntu
(49631040263), macOS (49631040244), Windows (49631040250), Coverage
(49631040187) and Sanitizers (49631040237); Format failed (49631040536,
maintainer-managed). All thirty-two tensor C++ registrations verified.

Add reduction of one axis or a componentwise no larger multidegree.
Prevalidate the full requested shape; preserve precision and source.
Construct candidates by native two-sided inverse elevation of strided
univariate fibres, reducing axes in increasing index order. Reuse the
univariate reduction interface, including its local residual calculation,
but discard those local bounds rather than summing them. Certify the
final tensor candidate separately by subtracting it from the original
at the original multidegree and taking the maximum magnitude of the
residual coefficients. Nonnegative tensor Bernstein basis functions form
a partition of unity on the unit box, so for Bounds this is an outward
uniform error certificate; for Approximation it is an estimate only.
An unchanged multidegree returns an independent copy and zero error,
including uncertain coefficients and zero-dimensional tensors. No optimality,
axis-order independence, derivative-error or extrapolation certificate is
claimed. No conversion to monomials or centralisation. Reused univariate
local certificate computation is redundant work; optimization is deferred.

Four additional DP/MP approximate/validated public-header registrations
check exact inverse elevation on multiple axes, strided fibres, nonzero
residuals, final rather than summed axis errors, identity, zero and constant
shape, invalid axes/degrees, zero-dimensional tensors, precision and source
independence, interval coefficients, whole-box residual inclusion and
outward non-dyadic weights. No prior assertions, bindings, workflows or
gitlinks changed. No local build or apply-format; CI pending. Next: native
tensor sweeping.

## 2026-12-15 — Shared native Bernstein coefficient sweeping

Reference 17f4169b9bef1b8bcb5c03b4248e335dfb960da9 passed Ubuntu
(49634190067), macOS (49634190005), Windows (49634189711), Coverage
(49634190879) and Sanitizers (49634189991). Format was not returned by the
workflow query. All thirty-six tensor C++ registrations are functionally
verified.

Add tensor sweep(cutoff), retaining the anisotropic multidegree, dense
cardinality and precision. Extract the existing univariate coefficient loop
into a shared internal kernel. The inclusive cutoff compares whole coefficient
magnitudes; zeroing selected coefficients returns their maximum magnitude,
not their sum. The tensor partition of unity certifies the uniform perturbation
on the unit box for Bounds; Approximation returns an estimate only. No
derivative or extrapolation certificate is claimed. Complexity is linear in
dense cardinality. No implicit degree reduction.

Four additional DP/MP approximate/validated registrations cover anisotropic
and inactive axes, inclusive cutoff, repeat and zero sweeps, all coefficients
discarded, constant and zero-dimensional shapes, precision and independent
copies, one-axis parity with univariate sweeping, whole uncertain magnitudes,
residual hull and point inclusion, and outward non-dyadic weights. Existing
assertions, bindings, workflows and gitlinks unchanged. No local build or
apply-format; CI pending.

### Arity architecture: audit and proposed direction

Polynomial<I,X> provides a single implementation with UniIndex and MultiIndex
aliases, IndexTraits and arity-specific construction helpers. Chebyshev currently
has two independent public templates, using SortedExpansion<UniIndex,X,IndexLess>
and Expansion<MultiIndex,X> respectively. Bernstein currently has two public
templates with dense control coefficients; the tensor also owns MultiIndex
degrees, and several tensor algorithms invoke the univariate class for fibres.
Composition already lifts univariate Bernstein coefficients into a one-axis
tensor. The mathematical distinction between scalar and vector arguments is
useful; independent full implementations are not intrinsically required.

Evaluate a common index-parametrized implementation per basis (rather than a
common storage across different bases), retaining univariate/multivariate
aliases or compatibility facades. For Chebyshev, assess a common sparse expansion
and IndexTraits-based operations without silently changing ordering or overflow
checks. For Bernstein, assess a canonical dense control-net kernel with scalar
and tensor index policies, extracting fibre algorithms independent of either
public class before considering an alias migration. Keep degree distinct from
mathematical degree and retain zero-dimensional versus one-dimensional
semantics. No conversion to monomials as a substitute for native kernels.
Compare scalar and one-axis tensor contracts on DP/MP approximate and Bounds,
including mixed evaluation, composition, calculus, restriction, certificates,
zero cases, precision and linkage. Audit forward declarations, overload
resolution, explicit instantiations, Python registrations and downstream
callers before replacing public types; aliases alone do not guarantee ABI
compatibility. Preserve all existing tests and Python names. The current
increment is deliberately API-additive; do not infer approval for an
incompatible migration or a general Taylor/PolynomialModel refactor. Decide
the concrete architecture before extending tensor Python bindings and Function
models; record any measurable performance tradeoff in A4.

## 2026-12-15 — Arity audit against monomial usage and native reduction kernel

Reference 8cf75dec5cab9a4305705bfa0ac261a6f87b1451 passed Ubuntu
(49639125536), macOS (49639125654), Windows (49639125678), Coverage
(49639125674) and Sanitizers (49639125550). All forty tensor registrations
verified; Format not returned in the query.

The relevant usage baseline is the established monomial Polynomial, not
the newly introduced Chebyshev and Bernstein classes. Organization-wide
indexed search returned 13 files containing UnivariatePolynomial and
four containing Polynomial<UniIndex, all within Algebra. In contrast,
MultivariatePolynomial returned fourteen Algebra and ten downstream
files, and Polynomial<MultiIndex returned five Algebra and three
downstream files. The only indexed UniIndex occurrence outside Algebra
was a UnivariateMonomial alias declaration in Function's function.decl.hpp.
These counts are overlapping indexed file results, not call counts or
an exhaustive dependency audit. TaylorModel at Function fec891a uses
Polynomial<MultiIndex,CoefficientType>, vector arguments and runtime
dimension. ScaledFunctionPatch exports multivariate polynomial(s);
Evolution hybrid_enclosure.cpp consumes this representation. This
supports prioritizing a canonical runtime-dimensional kernel, with
univariate conveniences as thin facades where useful; an IndexTraits
implementation like Polynomial<I,X> remains a candidate. Preserve
existing public names, numerical semantics and tests. No model-specific
arity class or Taylor refactor is needed for this decision.

Extract inverse-elevation candidate construction into an internal dense
coefficient vector kernel independent of the public scalar and tensor
polynomial classes. Preserve endpoint recurrences, midpoint averaging,
precision and operation order. The univariate entry point still certifies
its own residual at the original degree; the tensor reads and writes
strided coefficient fibres directly, certifying only the final tensor
residual as before. This removes redundant per-fibre elevation,
subtraction and norm computations; actual speedup remains unmeasured.
Existing tensor elevation still uses univariate fibre objects; this is
an incremental decoupling, not a completed class unification.

Extend the four existing tensor degree-reduction registrations with
scalar/tensor candidate and certificate comparisons for degree one to
five and every lower target (including identity), plus uncertain
non-dyadic controls for Bounds DP/MP. Retain all independent analytic
and containment checks; the parity checks supplement them. No public
API, header declaration, binding, dependency or workflow changes.
No local build or apply-format; CI pending.

## 2026-12-15 — Shared strided Bernstein elevation kernel

Reference a70b8c388cf45c9a6d7629653f13624c8a259e52 passed all five
functional workflows: macOS (49641551302), Coverage (49641551346),
Sanitizers (49641551264), Windows (49641551419) and Ubuntu
(49641551319). All forty tensor registrations, including the expanded
reduction parity checks, are verified. Format was not returned.

Extract the existing native degree-elevation recurrence into an
internal kernel taking a source fibre and a distinct preallocated
destination fibre, with explicit strides. The scalar entry point
uses stride one; tensor elevation writes directly to the result
control net. Retain all degree/cardinality preconditions at the
public entry points, the original precision, endpoint copies and
descending recurrence with the same arithmetic order. No monomial
conversion, numerical shortcut or changed enclosure contract.
The tensor no longer allocates two temporary univariate polynomial
objects per fibre for elevation. The destination itself is unchanged
in size; actual performance effects remain to be benchmarked.
Reduction residual certification and additive arithmetic also use
the new elevation path. Subdivision and calculus still use public
univariate fibre objects and are subsequent decoupling targets.

Extend the four existing tensor elevation/subdivision registrations
with coefficient parity on degrees zero through three elevated to
every degree through five, six distinct fibres on the middle axis
of a three-dimensional tensor, original coefficient preservation,
shape and precision checks. Bounds DP/MP cases add uncertain
non-dyadic coefficients and independent analytic outward enclosure.
All earlier assertions remain, including invalid degree and axis,
zero-dimensional and inactive-axis cases. No public API, binding,
gitlink or workflow changes. No local build or apply-format.

## 2026-12-15 — Canonical Bernstein tensor and scalar facade

Following the maintainer's explicit direction, discontinue the Detail
namespace approach. Use the existing multivariate polynomial class template
as the canonical owner of the control net, degree shape and private numerical
kernels. Keep the existing public univariate type as a scalar-argument facade
owning a one-axis canonical tensor by value, not a second dense representation.
Its degree, cardinality, precision, constants, basis, elevation, reduction,
addition/subtraction and scalar operations, norm, range and sweeping now
delegate to that implementation. The scalar indexing and evaluation interfaces
are retained; the latter still uses the original promoted scalar arithmetic
so that degree-zero and mixed-precision evaluation semantics do not change.
The native de Casteljau recurrence, elevation and inverse elevation
are private static members of the canonical class, accessible to the facade
via friendship. No new operations class or Detail namespace is introduced.

This is a structural migration of Bernstein storage, not merely a namespace
rename. Remaining scalar product, basis transforms, composition, subdivision
and calculus still have specific implementations; in particular tensor
subdivision/calculus still call scalar fibre operations. Consolidate these
without circular delegation, preserving rounding and range certificates.
Then apply the same private-member principle to Chebyshev after auditing its
different sparse representations. Public source names and signatures are
retained; the univariate object layout changes, so no binary compatibility
is claimed. The additional one-axis index metadata has a possible cost;
measure in A4 rather than assuming a speedup for scalar clients.
No change to the monomial Polynomial or TaylorModel classes.

Four existing tensor registrations also exercise scalar facade copies,
shape changes, arithmetic, subdivision, calculus, sweeping and oversized
degree rejection. All previous assertions and registrations remain intact.
No binding, gitlink or workflow changes; no local build or apply-format.

Baseline 8fad2e1 CI at publication: Windows success (49643981343); Ubuntu success (49643981256); macOS success (49643981254); Sanitizers success (49643981189); Coverage success (49643981461). Format not returned.

## 2026-12-16 — Index-parametrized Bernstein polynomial and aliases

Reference 2f9553af1b3993f57cad90a657855f3fca1e1f2b passed all five
functional workflows: Ubuntu (49644867170), macOS (49644867285),
Windows (49644867312), Coverage (49644867340) and Sanitizers
(49644867193). Forty tensor registrations verified; Format not returned.

The maintainer explicitly rejected a scalar wrapper containing a tensor,
and requested the same index-parametrized architecture as Polynomial.
Replace both Bernstein class definitions with BernsteinPolynomial<I,X>,
with UniIndex and MultiIndex aliases in declarations.hpp. Store the
native degree index I and a single coefficient vector directly; use
IndexTraits<I> for argument and argument-size types. Share construction,
shape checking, coefficient storage, arithmetic, power, elevation,
reduction, subdivision, calculus, sweeping, norm and range. Scalar and
tensor input promotion, monomial conversion and composition retain their
existing representation-specific arithmetic paths where needed, using
compile-time selection rather than separate classes. Tensor subdivision
and calculus now operate directly on strided control fibres; affine
restriction can still use the one-axis instantiation. No wrapper,
operations class or Detail namespace. All existing source names and
scalar/tensor usage remain supported; explicit instantiations now name
the concrete template. The scalar constructor still checks narrowing.
The canonical native-index constructor, scalar degree(axis) and default
axis for tensor calculus are additive API conveniences. Adapt four
Python binding selections to unambiguous lambdas; exported names and
tests are unchanged. Object layout and mangling change; no ABI promise.
Retain existing facade regression assertions under the indexed-arity
name and add compile-time identity, distinctness and argument/index
checks. Existing analytic, outward enclosure, mixed precision, Python
and tensor tests are preserved. No dependency or workflow changes.
No local build or apply-format; CI pending. Benchmark scalar and tensor
costs in A4 rather than assuming improvement. Chebyshev is the next
index-parametrized migration after Bernstein CI validation.

The candidate tree prepared on December 15 was reviewed on December 16
against the green baseline. Keep the existing non-owning expansion-index
access in the multivariate monomial-degree audit; avoid copying each index.
The static audit checks the eight explicit instantiations and all eighty
existing C++ suite registrations (forty tensor). CI remains the build and
numerical validation gate; no local compile is claimed.

## 2026-12-16 — Index-parametrized Chebyshev polynomial and aliases

Reference e94a942fc6fbae783e6e45a675430c17f930eb65 passed Ubuntu
(49760834173), macOS (49760834118), Windows (49760834289), Coverage
(49760833902) and Sanitizers (49760834296). All eighty Bernstein C++
registrations (forty tensor) are verified; Format not returned.

Migrate directly to ChebyshevPolynomial<I,X> with UniIndex/MultiIndex
aliases, following Polynomial and the verified Bernstein architecture.
Retain the existing sparse storage types: SortedExpansion<I,X,IndexLess>
for the scalar instantiation and Expansion<I,X> for the tensor
instantiation. The different ordering and accumulation policies are
intentional, not new wrappers. Use IndexTraits for argument and size
types. Common storage access, magnitude contracts, algebra dispatch,
merge, scalar arithmetic and lifecycle operations have one definition.
Preserve existing native arity-specific evaluation, conversion, product,
calculus and affine algorithms through compile-time selection. Move
composition, calculus emission and tensor conversion helpers and the
evaluation workspace into private members; retain the previously public
scalar _evaluate for source compatibility. Remove both Detail namespaces
and the redundant nested ChebyshevPolynomial alias (no in-organization
use found in indexed search); use the public namespace aliases instead.
No ABI compatibility promise. Preserve all eight explicit DP/MP
instantiations and existing Python names/signatures. Add compile-time
alias and argument identity checks in the independent linkage test.
No existing numerical assertions removed. No gitlink, workflow, Taylor
or monomial Polynomial changes. No local build or apply-format; CI pending.

## 2026-12-16 — Indexed Bernstein Python bindings

Expose the MultiIndex Bernstein instantiation for all four coefficient
types using the same index-parametrized exporter as the UniIndex
instantiation. Preserve the existing scalar Python signatures and class
names. Bind tensor construction and coefficient access, conversion, native
arithmetic, mixed evaluation, per-axis and componentwise degree changes,
subdivision, calculus, affine restriction, sweep, norm and validated range.
Reuse the existing homogeneous composition-vector exporter for both bases;
register all four composition combinations after registering the relevant
polynomial types. Preserve empty-vector prototypes and reject incompatible
dimension/precision in vector assignments. Tensor item access rejects
invalid dimensions and indices with IndexError. No new C++ polynomial
representation or numerical algorithm is introduced.

Six additional Python parametrizations exercise DP/MP approximate and
validated operations, zero-dimensional outer composition, cross-arity
composition, mixed evaluation, shape/degree checks, coefficient mutation,
reduction certificates, and outward interval containment. The existing
scalar and Chebyshev tests are retained. No local build or apply-format.

Use explicit component inspection of MultiIndex in Python tests, because
its current binding does not implement value equality. Tensor composition
is also exposed as a method after both homogeneous vector types are registered.

Baseline ce5a8e0: all five functional workflows passed: Coverage (49763993733); Sanitizers (49763993729); Ubuntu (49763993829); macOS (49763993802); Windows (49763993801). Format not observed. Chebyshev indexed migration verified.

## 2026-12-16 — Python smoke coverage and matched C++/Python tutorials

The maintainer clarified that Python must be tested primarily by a
smoke test, and that the C++ and Python tutorials must be functionally
equivalent. Numerical regression coverage belongs in native C++ tests;
the tutorials exercise realistic API use in both languages. This
supersedes the previous exhaustive Python-test matrix for these bases.

Reference b11952d5d5419ce84872a247a005217050b2d36c passed Coverage
(49806219235) and Sanitizers (49806219183). Ubuntu (49806218985),
macOS (49806219051) and Windows (49806219308) failed in Debug Python
tests only; all seven Debug jobs failed there while Release jobs
passed. Job logs/annotations were inaccessible through the connector,
so individual pytest failure messages are not confirmed. Static
inspection found a name collision (Ariadne range shadows builtins.range)
and an overstrict singleton oracle for cubic composition. The proposed
test-only repair 3904abb14aeafbeb9b20c901441826e48f907b47 was created
but not published; main remained b11952d. It is superseded by this
explicitly requested tutorial/smoke policy.

Keep the monomial Python smoke test and replace duplicated Chebyshev
and Bernstein numerical Python cases with one compact parametrized
binding smoke test for the four supported coefficient types. It checks
aliases, construction, invocation and result types for both arities.
Do not delete or alter any native C++ numerical tests. The matched
polynomial tutorial sections now use the same examples and operations
in DP/MP approximate and validated configurations: native basis
construction, monomial conversion, calculus, affine pullback, all four
composition arities, Chebyshev sweeping/truncation, Bernstein degree
elevation/reduction, subdivision, sweeping/norm and validated ranges.
The cubic composition example remains in both tutorials as a numerical
demonstration, not an exact-singleton Python oracle. No kernel, binding,
gitlink or workflow changes. Existing non-polynomial tutorial sections
are untouched; this change establishes parity for the polynomial
sections, not an audit of every unrelated tutorial feature.
No local build or apply-format. A3 remains open until the smoke and
both tutorial executions pass CI.

## 2026-12-16 — A3 gate and first A4 benchmark

Reference cf1085a39b3a3ef5a1bef8d4931bb611eea67b53 passed macOS
(49815415279), Ubuntu (49815415189), Coverage (49815415488),
Windows (49815415200) and Sanitizers (49815415045). All seven
Release configurations built and executed both language tutorials;
all seven Debug configurations passed the Python smoke tests.
Format was not returned. A3 functional gate is closed.

Add the standalone benchmark_polynomial_bases executable to the
existing benchmarking target, with no numerical kernel or API changes.
The first workload compares the same separable polynomial on a physical
centered box; prepare the unit-coordinate monomial separately for
Bernstein. Cover true scalar and one-, two-, three-axis tensors,
degrees 2/4/6/8 and DP/MP128 approximate/validated. Independently
report conversion, evaluation, and validated range timing using the
existing Runner, coefficient count and inline-byte proxy, point
error/width and full-box bound width. Known analytic values/extrema
serve as validated containment checks. The monomial range baseline
is interval Horner evaluation. Preparation and reporting are excluded
from timings. No measurements or speedup claims yet; inline bytes
are not actual heap usage. Document scope, coordinate fairness and
remaining nonseparable/anisotropic, arithmetic, subdivision and
measurement work. No new Python regression tests, no changes to
tutorial parity, gitlinks or workflows. No local build or apply-format.

## 2026-12-16 — Fix confirmed MSVC benchmark name hiding

Reference 7cb24772fe7ed90aed3a637ca02550e942c69bd7 passed Ubuntu
(49819767725), macOS (49819767692), Sanitizers (49819767727) and
Coverage (49819767665). Windows (49819767821) failed in the
Release benchmark build step on x86 (153498650634) and ARM
(153498650485); both Debug configurations passed. Codecov reported
95.83%, unchanged from cf1085a. The maintainer supplied the x86
MSVC compiler diagnostic: C4459, local declaration of 'two' hides
Ariadne::two in numeric/twoexp.hpp:103, promoted to C2220 by /WX.
Rename the local coefficient to two_value, including its sole use
in the centered-to-unit coordinate transformation. This preserves
the workload, numerical arithmetic, and timings. No flags changed
or warnings suppressed. The earlier uncommitted portability candidate
b7eedb6a0bc623ca08b24f49e9a64e8e4ad66cb3 was not published and
is superseded by this targeted diagnostic-based fix. No local MSVC
build or apply-format; CI must verify the correction, including ARM.
A4 remains open.

## 2026-12-16 — Equal-partition validated bounding benchmark

Extend the separable validated workload with identical uniform
physical partitions at levels 0..3. Compare interval Horner on
physical cells, Chebyshev affine pullback from the original
representation, and native recursive Bernstein subdivision.
Aggregate outward endpoints; validate the known extrema in each
partition result. Measure each fixed budget independently and
measure the full sequential search for a common enclosure target
[-n/64,n+n/64], including unsuccessful attempts and reporting
failure explicitly. Basis conversion is outside the partition
timings; restriction, subdivision, evaluation and hull aggregation
are included. Form approximate point errors in working precision
before double reporting. No changes to kernels, Python, tutorials,
dependencies or workflows. No local execution or apply-format.
This candidate does not yet include nonseparable or anisotropic
workloads, native arithmetic timings, normalized timing batches,
or observed partition results.

Baseline d8ad16f: macOS (49822317015), Windows (49822317014),
Coverage (49822317139), Sanitizers (49822317100) succeeded.
Ubuntu (49822317893) failed only in ARM GCC Debug dependency setup
(job 153507794570); all seven other jobs succeeded. Both Windows
Release benchmark builds passed, confirming the name-hiding fix.
Proceed with this benchmark-only increment despite the incomplete
Ubuntu gate, since the observed failure preceded compilation; its
underlying dependency error is not diagnosed. New CI must verify
all platforms. No performance measurements for the new workload yet.

## 2026-12-16 — Coupled anisotropic benchmark and native arithmetic

Reference 26f731acd688ebf9d7a4e99292d9007682211b11 passed macOS
(49825309185), Ubuntu (49825309144), Sanitizers (49825309260),
Coverage (49825309117) and Windows (49825309413). The maintainer
returned polynomial_bases_results_v2.txt; the separable validated
benchmark reaches the common target in 32/32 Bernstein cases (level 1)
and 8/32 each for monomial and Chebyshev (degree 2). The plan records
the measured timings and limitations, including the aligned extrema.

Add half the product of shifted bumps plus one quarter of each
of the first two factors, with mixed monomials, anisotropic degrees
(2,4) and (2,4,6), and analytic range [0,1]. The sum is neither
additively nor multiplicatively separable across axes (corner
identities fail). Its maximizer is at alternating +/-1/3,
deliberately not dyadic; the origin value is exactly
((15/16)^(n*(n+1)/2)+15/16)/2.
Compare conversion, evaluation, and the same uniform partition
protocol with target [-1/64,1+1/64]; generalize the previous target
to use the known upper extremum without changing the original cases.
Measure native addition and multiplication with q=1+t_0*t_1,
including output cardinality and independent point checks. Measure
only arithmetic, not preparation or evaluation. Eight new numerical
configurations; 48 arithmetic records. No kernel, binding, tutorial,
dependency or workflow changes. No local execution or apply-format.
Timing normalization, host metadata and adaptive bounding remain
open. CI and actual measurements required before A4 closure.

## 2026-12-16 — DP adaptive bounding and end-to-end conversion benchmark

Reference 3c810f1a95baec13026a96bd18aa20ef3970843f passed all five
functional workflows: Ubuntu (49827503667), macOS (49827503710),
Sanitizers (49827503664), Coverage (49827503725), Windows (49827503660).
The returned v3 log establishes coupled uniform target success
Bernstein 4/4, Chebyshev 2/4, monomial 0/4. The maintainer clarified
that DP performance at higher stack levels is the priority, not MP
optimization. Keep all existing functional support and experiments;
new adaptive benchmarking is DP validated only.

Add a shared best-gap-first adaptive search with certified minimum
and maximum brackets, common original monomial point witnesses,
absolute tolerance 1/64, maximum 512 leaves and depth 24.
Root center/corners and child centers are sampled; no analytic
extremum is used for selection or stopping. Retain all partition
leaves and intersect child bounds with the parent. Select the leaf
with maximum unresolved endpoint gap and bisect cyclically.
Measure original interval evaluation, native Chebyshev affine
restriction and native Bernstein subdivision on the same search
policy. Report separate native and end-to-end times, including
centered-to-unit monomial composition for the latter Bernstein case,
counts and explicit convergence status. Check known extrema and
certificate consistency only outside timed search. Four physical
workloads (separable d=8 and coupled, n=2,3) yield twelve records.
Simple linear scanning, unchanged seven-sample timing, no production
solver changes, no MP optimization, no new Python tests, no changes
to kernels, tutorials, dependencies or workflows. No local execution
or apply-format; CI and measured results pending. A4 remains open.

## 2026-12-16 — Select benchmark precision through the existing parameter matrix

The maintainer clarified that prioritizing DP performance does not
justify a DP-only adaptive implementation. Generalize the existing
adaptive cell, result and search functions by the validated coefficient
type; derive working precision from the original monomial or the cell.
The search, certificate, tolerances, budgets, coordinate transformation
and reporting are unchanged. DP and MP128 use the same implementation.

Register the precision axis using Benchmarking::Parameter<std::string>
and Benchmarking::Matrix, already provided by the pinned benchmarking
dependency. The --precision option accepts dp, mp128, or a comma-separated
list (default dp,mp128, preserving the previous precision selection).
It controls every workload, including the adaptive search, not just
the new workload. Both approximate and validated run for each selected
precision; adaptive searches remain validated only. Use --precision dp
for the prioritized performance measurements. No dependency or workflow
changes. No numerical kernel changes or MP-specific optimization.
Reference 69d2900 CI was not yet complete when preparing this correction.
No local compilation, benchmark run or apply-format.

## 2026-12-17 — Bernstein affine restriction via native subdivision

Function benchmark 3ccc7c8 reported a severe contained-subbox cost:
for the same degree-eight interpolant, native Bernstein full depth-two
bounding took about 4.7 us but subbox bounding about 90 us. At degree
128 sampled Bernstein, tanh radius 1, subbox took 273950.416 us.
The scalar fibre affine_restrict used general polynomial composition,
increasing intermediate representation degrees at each recurrence.
Replace this path for contained forward point maps by native
de Casteljau restriction. Retain the general composition path for
uncertain parameters, reversal, extrapolation or inconclusive split
containment. Both offset and scale must be singleton Bounds after
minimum-working-precision conversion; outward right endpoint and
relative split are checked. Approximate arithmetic uses its point
parameters. For nondegenerate interior maps keep [0,b], then the
right child at a/b. For edge-aligned maps take one cut, identity
preserves the control net, and collapsed maps repeat the point
evaluation at the original degree. Direct low-degree blossom
formulas avoid an unnecessary division and preserve exact dyadic
linear/quadratic coefficients. Tensor restriction continues to apply
the scalar routine to fibres, keeping degrees and inactive axes.
For degree n, two triangular de Casteljau cuts require O(n^2)
coefficient operations; no measured speedup claimed yet.

Add independent analytic coefficient tests for u^8 on [1/4,3/4],
degree-128 elevated coordinate, tensor u^4*v^3 on anisotropic
subintervals with inactive axis, endpoint/identity/collapse, and
general-composition equivalence for reversed/extrapolating/uncertain
maps. Test uncertain outer coefficients and mixed MP precision.
Instantiate DP/MP approximate and Bounds. Validated tests require
inclusion of exact dyadic references plus tight coefficient radii;
approximate tests use absolute tolerance. Existing exact low-degree
assertions unchanged. No dependency, public signature or general
composition changes. No local build or apply-format.
Maintainer explicitly requests a formatting checkpoint: verify
Algebra CI, stop for maintainer apply-format, then verify formatted
HEAD and obtain authorization before updating Geometry or Function.

## 2026-12-17 — Portable exact dyadic restriction test tolerance

Maintainer applied format at 1c4ca089fee3fcccf66d683a7ebe3395306cb111,
parent 15f9a2aaa00115a74bf907b57ec108e0296ece30. The reported validated
DP and MP128 restriction cases abort in ExactDouble::_checked_long_double
at the first independent power blossom coefficient check. The new
test used 1e-10_x: on platforms where long double exceeds double
precision this decimal literal fails the exact representability
precondition. Replace both validated tolerance literals with
0x1p-34_x and both approximate tolerances with 0x1p-34, exactly
2^-34 (about 5.82e-11), stricter than the previous decimal target.
All analytic references, inclusion checks, degrees and scenarios
unchanged; no production code changes. This is a test literal error,
not evidence of an invalid restriction enclosure. CI must still
verify numerical accuracy. Start from the formatted tip, no local
build or apply-format. The maintainer authorized updating the
dependency tip after formatting; defer propagation to Geometry and
Function until the corrected Algebra functional and Format gates pass.

## 2026-12-18 — Native activation parity, Algebra

ACT-13 adopts Interval 643f32cb1f3a8aa5da6f0b0b865aa18eb50cf7df
(6/6 green) and Benchmarking 3f5a535280d6d7a979b3fa9c435b395945a568fa,
so both paths resolve Utility 245c5fa. Numeric's shared unary variants
now contain Sigmoid and Softplus alongside Tanh. Extend the normal
algebra dispatch rather than adding a parallel activation-specific API.

For y=sigmoid(c+t), use y'=y-y*y with the native scalar kernel for y_0.
For z=softplus(c+t), use z'=sigmoid(c+t) and recover the previous sigmoid
coefficients from (i+1)z_{i+1}; divide separately to avoid integer
products in the denominator. This supports lazy Series and AnalyticFunction,
and existing differential composition. Graded uses the full chain rule
for non-linear arguments, computing the logistic prefix for softplus;
this deliberately prioritises correctness over cached prefix optimisation.
Normed algebra uses a degree-19 Taylor polynomial with a certified
order-20 interval derivative remainder, not the legacy _compose3's
monotonicity assumption. This generic path still needs concrete backend
instantiation verification. Fixed second univariate differential supplies
an actual two-element coefficient array rather than pointer arithmetic
across two member subobjects. Python Series exports both activations;
shared define_transcendental provides differential overloads.

Tests preserve all existing cases and add independent exact coefficients,
rational inclusion, uncertain centres through order 12 (DP/MP), nonlinear
graded composition, univariate derivatives and polymorphic dispatch;
C++ and Python tutorials demonstrate the new operations. Do not propagate
past Symbolic. Function still requires its own model/certificate support.
No local build or apply-format.

## 2026-12-18 — ACT-14: concrete multivariate and fixed activation jets

The shared second-order fixed multivariate operation had an ill-formed
compose call (three arguments to the univariate constructor, one to
compose). Pass the univariate expansion and the multivariate argument
separately, as in the first-order implementation. Preserve the precision
of the covector outer product by constructing its matrix with the
coefficient characteristics, rather than a default-precision matrix.
Both corrections are exercised by sigmoid/softplus on fixed differential
objects, in DP and MP. Test the full chain rule on g(u,v)=u+2v+u^2 at zero,
including a nonzero inner Hessian and mixed derivative. Cover the existing
arbitrary-order multivariate jets, fixed first/second univariate and
multivariate jets, and the exposed Python multivariate DP/MP APIs.
The fixed classes themselves have no separate Python bindings at this tip;
no Python-only API is introduced for these legacy classes. The real normed
backend is TaylorModel in Function, with explicit template instantiations;
verify it there, rather than claiming validation from a mock implementation.
No change to the dependency pins, no apply-format, no propagation beyond
Symbolic.

## 2026-12-18 — ACT-15: first-order univariate jet composition

ACT-14 9f01b764be76a3a82d12ecb453eb4980394a3942 failed compilation in
its new fixed-jet tests. The generic UnivariateFirstDifferential
AlgebraOperations::apply calls compose, but the first-order class did
not define that overload (the second-order class already does).
The macOS Clang diagnostic supplied by the maintainer confirms this
for both activation operators and both DP/MP bounds types. Implement
compose(df,dg) as (df.value(), dg.gradient()*df.gradient()), following
the existing second-order hidden-friend pattern. Preserve all ACT-14
tests, and add direct composition and tanh regressions to exercise the
shared path independently of sigmoid and softplus. No gitlink changes.
ACT-14 also failed Format; the maintainer handles apply-format.
No local build. Verify the new functional CI before Geometry.

## 2026-12-18 — ACT-19: disambiguate the validated activation remainder

The Function ACT-18 macOS Release diagnostic supplied by the maintainer
reports sixteen ambiguous pow calls in compose_normed_activation:
Sigmoid and Softplus on each of the eight TaylorModel instantiations
(validated raw, bounds, upper interval and approximate; DP and MP).
DegreeType admits competing integral and Natural conversions. Pass Nat
explicitly to select pow(PositiveUpperBound<F>, Nat), whose implementation
rounds upward and preserves a positive upper bound. Do not select the
approximate signed-exponent overload or change the truncation order,
coefficient recurrence, domain, remainder formula or model dispatch.
Algebra's formatted parent 2d8484a passed all six workflows, but its
coverage did not instantiate the concrete Function normed backend.
Verify Algebra first, then propagate via Geometry and Function; the
Function gate remains necessary for all sixteen concrete instantiations.
No test assertion changes, local build, apply-format or gitlink changes.

## 2026-12-18 — EOP-06: inverse circular Series and dyadic-tag migration

Interval EOP-05 b642fc864db83929dd4815a38745f43b88d35039 passed all
six workflows including Format. Propagate its gitlink (Numeric transitively
168bee1) and replace both pow(two, static_cast<int>(sfp)) expressions in
the exponential scaling path with Ariadne::exp2 of the same exponent.
This preserves TwoExp and exact Dyadic scaling; do not rename local
two identifiers or change the exponential algorithm.

Implement the inverse-sine and inverse-cosine coefficient recurrence:
both satisfy (1-x^2)y''-xy'=0. At x=c+t, for d>=2,
d(d-1)(1-c^2)y_d=c(d-1)(2d-3)y_(d-1)+(d-2)^2 y_(d-2).
Use the correct scalar function for degree zero and +/-1/sqrt(1-c^2)
for degree one. Divide incrementally to avoid integer products of
degree factors. The recurrence assumes the centre (including a validated
interval of centres) lies strictly inside (-1,1) for derivatives; it is
not a certificate across the endpoints. Degree zero uses the native
function, and endpoint/nonanalytic certificates remain Function work.
Do not change existing Series algorithms or the Abs nonanalytic rejection.

FiniteSeries previously discarded every returned coefficient. Initialize
its fixed-size storage from the centre (no default constructor required
for the scalar), and store each coefficient in order. The new DP/MP
tests compare finite and lazy coefficients, including precision and
degree zero. Replace obsolete Asin/Acos not-implemented expectations
with positive analytic tests; retain the Abs rejection. Exercise known
Maclaurin coefficients, nonzero-centre identities, validated range
coefficients and AnalyticFunction dispatch; expose asin and acos on
all four existing Python Series types with corresponding tests.

No new normed or graded approximation algorithm in this increment.
The following increments must implement tan/asin/acos/atan in Graded,
audit differential representations and complete normed asin/acos/atan
with rigorous remainders. Review any remaining Series/Pow limitations
before closing Algebra. No other Gitlink, workflow, local build or
apply-format changes. Keep both campaigns in Algebra until the
functional gate and maintainer formatting checkpoint are satisfied.

## 2026-12-18 — EOP-07: disambiguate Python series test absolute value

EOP-06 passed Format, Coverage and Sanitizers, and the four Ubuntu
Release jobs. Ubuntu Debug Python tests and the macOS workflow failed.
The supplied Python log identifies a test namespace collision: the
wildcard import replaces Python's built-in abs with Ariadne's overload,
which attempts to return an unregistered Positive<ApproximateNumber>
from a native Python float. Use builtins.abs for both scalar error
checks after get_d(), preserving the 1e-14 tolerance, the four DP/MP
series types and all validated enclosure assertions. This fixes the
test's choice of absolute value, not the series algorithm. The generic
Ariadne abs return-type binding issue is distinct from this test failure
and is not changed here. No dependency, production code, local build
or apply-format changes. Graded and normed operations remain pending;
number subsequent increments after this corrective commit.

## 2026-12-18 — EOP-08: circular functions in incremental Graded arithmetic

EOP-07 1e5a8938ead02b47e02709407f5688b8d7fdcdd4 passed all six
workflows, including the Python regression and Format. Implement the
four remaining smooth circular Graded operations. Tangent integrates
r'=(1+r^2)a' coefficient by coefficient. The shared inverse-circular
helper constructs the derivative denominator 1+a^2 (atan), or
sqrt(1-a^2) (asin/acos), uses the existing graded square-root and
reciprocal recurrences, and integrates the convolution with a'.
Use scalar sqr for the constant term to avoid unnecessary loss of
interval dependency. Degree zero uses the native function, and each
call appends exactly one coefficient. Derivatives assume a regular
constant term (no tangent pole or inverse-circular endpoint).
The helper recomputes the finite auxiliary series, like the existing
softplus implementation; it adds no cross-call cache and does not
change any existing approximation or default. This is formal graded
arithmetic, not a uniform polynomial remainder certificate.

Add DP/MP128 validated tests of a nonlinear argument (analytic
coefficients through degree four), comparisons against independently
implemented Series at two nonzero centres through degree eight, and
inclusion of point jets in an uncertain-centre jet. Keep all existing
tests. The audit also identifies incorrect second-order formulas in
fixed_differential.hpp and fixed_univariate_differential.hpp; these
will be handled and tested separately to isolate regressions.
Review graded and Series integer powers at zero centres separately.
No Gitlink, Python API, workflow, local build or apply-format changes.
The dyadic-tag migration in Algebra remains complete for audited
occurrences. Do not propagate to Geometry before the complete
Algebra gate and maintainer format checkpoint.

## 2026-12-18 — EOP-09: fixed differential quotient and half-Hessian chain rules

EOP-08 9fd00df passed all five functional workflows; Format failed.
Keep the maintainer's formatting checkpoint at the end of Algebra.
The fixed multivariate first derivative of a quotient used a plus sign
for the denominator contribution; correct it. Both second-order
representations store H/2, and their compose helpers already implement
H(f(g))/2 = f'(g) H(g)/2 + f''(g) grad(g) grad(g)^T / 2.
Correct the explicit multivariate square, sqrt, exp, log, sin, cos
and tan implementations to that convention, and the univariate square
factor multiplying the inner half-Hessian. Both fixed second-order Pow
overloads previously omitted the first-derivative inner-Hessian term
and the gradient outer-product contribution. Implement both terms.
All four fixed Pow overloads handle n=0 and n=1 without evaluating
singular negative powers of zero. For negative n use the value and
division by the nonzero base to form derivatives, avoiding subtraction
from the signed exponent; multiply factors in the numerical type rather
than overflowing integer products. Native scalar pow domain/limits
remain unchanged. Use exact integer 1 in the first-order asin/acos
derivative expressions, consistently with Numeric and Series.

DP/MP128 regression uses independently specified analytic derivatives
for nonlinear inner jets c+u+2v+u^2 and c+2t+t^2, checking values,
first derivatives, both diagonal and off-diagonal full Hessian entries
and signed powers including zero-centre cases. Exercise inverse
circular operations through their existing generic Series composition
and explicit first-order paths. The quotient test isolates the sign.
No existing tests removed. No Gitlink, Python API, workflow, local build
or apply-format changes. Non-smooth strict branches, remaining Series
and Graded power cases, Python parity and certified normed composition
remain separate increments before the complete Algebra gate.

## 2026-12-18 — EOP-10: strict smooth branches in differential arithmetic

EOP-09 ba18aec passed all five functional workflows; Format still
fails pending the maintainer's final Algebra formatting checkpoint.
Unify Abs, Min and Max in the four fixed differential representations
and the arbitrary-order multivariate and univariate representations.
The previous code used bool conversions or decide on uncertain
comparisons; the arbitrary-order univariate overloads were missing.
Reuse Numeric's strict_branch predicate: validated/effective values
require a proved strict comparison; approximate values use their
approximate comparison. Select the entire active jet, preserving
its coefficients, or throw when neither branch is established.
Retain existing tie rejection (including identical input jets) and
the argument-size preconditions. This is a conservative classical
derivative contract, not generalized differentiation or a certificate
for continuous approximation across nonsmooth points.

Add mixed overloads with the native scalar X in both argument orders,
lifting the scalar into a constant of the existing jet shape by copying
and assigning the scalar. Route Abs in the multivariate elementary
variant through the same branch implementation instead of the
nonanalytic Series path. Other variant composition remains unchanged.
Generic Number<Paradigm<X>> overloads and Python exposure still require
a separate audit; this increment does not claim their completeness.
Do not change Graded/Series nonanalytic handling or model semantics.

Add DP/MP128 tests for all six differential representations, including
active jets with different gradients and curvatures, both operand
orders, native scalar lifting, ties, overlapping validated centres,
crossing and touching zero, and dynamic variant dispatch. Also exercise
approximate branch selection in fixed univariate second derivatives.
Retain all prior tests. No Gitlink, workflow, local build or apply-format
changes. Next: Series/Graded powers, remaining nonsmooth/generic and
Python coverage, and normed composition before the final Algebra gate.

## 2026-12-18 — EOP-11: integer powers of Series and Graded

EOP-10 e5c2aa6 passed all five functional workflows; Format still
fails pending the maintainer's final Algebra formatting checkpoint.
For nonnegative n, the coefficient of t^d in (c+t)^n is
binom(n,d)c^(n-d) for d<=n, and zero otherwise. Form the binomial
factor in the numerical type and avoid evaluating 0^0 or dividing
by c. Retain the existing natural-exponent coefficient helper and add
explicit signed-integer Pow constructors for lazy and finite Series.
The negative-exponent recurrence retains the scalar regularity domain
and forms its signed factor in the numerical type, not machine integers.

Graded powers handle n=0,1,2 directly. For higher nonnegative powers,
retain the linear-in-degree recurrence at strictly nonzero scalar
centres (validated predicates must be proved; approximate predicates
use their approximate decision). Where this cannot be established,
compute the next coefficient by truncated exponentiation by squaring,
without division by the constant. This fallback costs additional
convolutions but handles zero and uncertain centres without imposing
an artificial singularity. For negative n retain the regular recurrence;
form products of integer factors in the numerical type. The underlying
scalar negative-power domain remains unchanged.

Add DP/MP128 regression cases with independently specified coefficients
for zero, negative and uncertain centres, exponent zero, truncation
below the order of vanishing, nonlinear inner jets, negative powers at
a regular centre, lazy and finite Series, and approximate Series.
No tests removed, Gitlinks changed, local build or apply-format run.
Python parity, generic nonsmooth overloads and certified normed inverse
circular composition remain open before the complete Algebra gate.

## 2026-12-18 — EOP-12: portable constexpr branch selection

EOP-11 c541fd8 passed macOS and Sanitizers but failed Ubuntu, Windows,
Coverage and Format. All Ubuntu and Windows Release jobs passed;
GCC 13 Debug (both architectures), MSVC Debug (both architectures)
and Ubuntu GCC Coverage failed. The maintainer's MSVC x86 Debug log
identifies C4702 (unreachable code, promoted to C2220 by /WX) at
GradedDetail::nonzero_constant's trailing return false (line 692).
Put each fallback return in its corresponding discarded constexpr
else branch. The supported comparisons, strict predicate, fallback
semantics and numerical algorithms remain unchanged. Preserve all
existing tests. The GCC diagnostic was not available via the connector;
this commit addresses the confirmed MSVC issue, not an asserted GCC fix.
No Gitlink, workflow, local build or apply-format changes.

## 2026-12-18 — EOP-13: explicit exponent promotion in Series

EOP-12 56e47d0 passed Windows, macOS and Sanitizers; Ubuntu, Coverage
and Format failed. The maintainer's GCC 13 Debug log confirms
-Werror=sign-promo in SeriesDetail::nonnegative_power_coefficient
at the pow(c, remaining) call for Bounds<FloatDP> and Bounds<FloatMP>.
The DegreeType overload of next_series_coefficient supplied an unsigned
short exponent, which promotes to Int when choosing between Int and Nat.
Normalize that exponent explicitly to Int at the helper boundary, as
already used by the signed-integer Series constructors. Every DegreeType
value fits Int on the supported platforms. Preserve the binomial formula,
negative-exponent recurrence, public signatures and all existing tests.
No Gitlink, binding, workflow, local build or apply-format changes.

## 2026-12-18 — EOP-14: certified normed inverse circular composition

EOP-13 647279d restores Ubuntu and Coverage (macOS and Sanitizers
also pass). Reuse the activation Taylor composition kernel for Asin,
Acos and Atan, preserving the existing compose_normed_activation entry
point and its numerical algorithm. The centre and radius enclose the
whole argument (including its error); the order-20 Series coefficient
on that range bounds the Taylor remainder of the degree-19 polynomial.
No monotonicity assumption on high derivatives is needed. The Horner
arithmetic and create_ball retain coefficient and remainder errors.

For Asin/Acos require the certified argument range to lie in [-1,1].
If a bound equals either endpoint, the derivatives may be unbounded;
use the directly validated scalar range as an uncertain constant instead
of a Taylor expansion. This preserves enclosure but not dependence or
precision. Reject ranges extending outside the domain rather than
silently clipping an uncertified argument. An overestimated argument
range may conservatively reject an otherwise valid inner function.
Atan uses the smooth Taylor path on finite real argument ranges.

DP/MP128 regression instantiates the actual NormedAlgebraOperations
entry points with a pointwise interval-evaluation algebra probe. Check
scalar oracle containment and absolute width on regular intervals,
existing activation compatibility, closed-domain endpoint range and
singleton inclusion, and rejection of out-of-domain enclosures. The
probe does not certify downstream TaylorModel storage or sweeping;
those concrete instantiations and tests remain required in Function.
No existing tests removed, Gitlinks changed, local build or apply-format
run. Remaining generic non-smooth operations and Python/tutorial parity
are separate increments.

## 2026-12-18 — EOP-15: rigorous higher-precision normed test oracle

EOP-14 22d91a3 failed all five functional workflows and Format.
The maintainer's CTest summary identifies the regular-point assertion
refines(expected, result.enclosure()) in test_algebra.cpp:265, not the
last recorded outside-domain exception check. The failing operation,
point, precision and endpoints are absent from the supplied summary.
The Taylor remainder formula is consistent on static review, but this
alone does not establish whether the failure is a numerical defect or
non-nesting independently rounded scalar and composition enclosures.

Use a 256-bit validated scalar reference at the same exact dyadic point.
Lift both DP/MP128 enclosures exactly to the reference precision and
require strict containment of the reference in both. This proves inclusion
of the value if the reference is valid; mere overlap is not accepted.
At the expansion centre retain the original native-enclosure containment
check, since Horner evaluates that very constant coefficient. Keep the
original error tolerance, every operation, centre, point, precision,
endpoint and domain rejection scenario. Inspect operation, precision,
centre, point and all three enclosures if either inclusion, the original
nesting comparison or the tolerance fails. No production changes: if
strict reference inclusion fails, investigate the numerical path rather
than relaxing the assertion. No local build, apply-format or Gitlink
changes.

## 2026-12-18 — EOP-16: generic-number differential branches

EOP-15 56e6f91 has passed Ubuntu Clang x86 Debug, GCC ARM Debug,
Ubuntu GCC Coverage and macOS Debug; no compilation or test failure
observed at this checkpoint. Five job failures precede compilation
(CMake configuration or sccache initialization); maintainer reports
GitHub failures, full diagnostic logs are unavailable. Other jobs are
still running. The complete functional gate is not yet certified.

Complete mixed Min/Max for Number<Paradigm<X>> in the shared lattice
dispatch of all six differential representations, converting the generic
operand to X at the precision of the jet, then selecting the established
strict branch. Constrain the new overloads to the actual generic Number
type and a supported conversion, avoiding interference with native X
or other convertible scalar calls. Preserve and implement the existing
four explicit UnivariateSecondDifferential generic-number overloads.
Validated conversion must retain uncertainty; neither ties nor overlapping
centres are resolved by guessing. Approximate comparisons retain their
existing decision policy. Do not change Abs, native dispatch or jet shape.

Extend the existing DP/MP128 six-representation branch tests with both
orders and both active branches of generic-number min/max, precision
preservation, tie and uncertain-overlap rejection. Also exercise the
approximate fixed univariate path. Retain all prior assertions.
No Gitlink, binding, workflow, local build or apply-format changes.
Graded and Series strict branches and Python/tutorial parity remain open.

## 2026-12-18 — EOP-17: strict local branches in Series and Graded

EOP-16 06d72f3 passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Implement the previously unsupported Abs coefficient in lazy and
finite Series by selecting Pos or Neg on a strict centre sign, using
the Numeric branch predicate. Reject zero and uncertain sign even
at order zero, preserving the existing local analytic contract.
Series represents unary expansions; binary Min/Max is not its API.

Implement Graded Min/Max/Abs as eager operations on whole jets,
and provide incremental compute dispatch appending one coefficient
at a time. Choose the active branch from the constant coefficient,
never from each higher coefficient. Require nonempty equal-length
jets for binary selection; reject ties and undecidable comparisons.
Mixed native and generic scalar overloads lift the scalar to a constant
jet with the same length, including degree zero, and retain both
operand orders. Numeric's strict_branch retains its validated versus
approximate policy. Ambiguous branch rejection occurs before append.
This is local smooth-branch arithmetic, not an enclosure across a cusp.

Add DP/MP128 regression for lazy/finite Series including interval
centres, both signs, zero/touching/crossing centres and approximate
coefficients; Graded tests exercise independent exact jet coefficients,
both operand orders and branches, native/generic scalar lifting,
incremental dispatch, incompatible lengths, empty jets, degree zero,
uncertain ties and absence of mutation on branch failure. Retain all
prior tests. No Gitlinks, bindings, workflow, local build or apply-format
changes. Remaining Graded scalar arithmetic and prefix recurrences
require a separate audit; Python/tutorial parity remains open.

## 2026-12-18 — EOP-18: Graded incremental prefix recurrences

EOP-17 813b778 passed Coverage and Sanitizers and had no functional
failures during preparation. Its complete gate is checked separately.
For incremental Nul/Pos/Neg/Hlf/Add/Sub/Mul/Div use the next coefficient
index from the result length, permitting complete input jets as well as
successively extended prefixes. Keep multiplication/division compatibility
checks, with explicit precision compatibility for Bounds/Approximation.
Sin/Cos append only the requested coefficient from a truncated sincos
calculation; the public sincos still computes the complete input.
Antidifferentiation accepts complete input or prefix, with an existing
integration constant. Permit degree-zero constants and repair the
make_graded_variable typo and create_graded characteristics construction.

DP/MP128 regression checks independently specified coefficients for both
full-input and streamed recurrences, nonlinear sin/cos, integration and
factory helpers, and exhausted-input rejection. No previous tests removed.
Separate the eager scalar arithmetic fixes from these recurrence changes
so that any regression can be localized. Preserve the incremental compound
update contract; audit downstream ProcedureDetail rejection branches at
Function's gate. No Gitlinks, bindings, workflow, local build or apply-format
changes.

## 2026-12-19 — EOP-19: eager Graded scalar arithmetic

EOP-18 878985a passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Complete eager scalar Add/Sub/Mul/Div in both operand orders. Add/sub
modify the constant coefficient as appropriate (scalar-left subtraction
negates the remaining coefficients); mul/div by a scalar act on every
coefficient. Scalar-left division uses the quotient recurrence with a
constant numerator, retaining the underlying coefficient algebra's
regularity domain. Lift scalar numerators using a zero with compatible
characteristics before assigning the scalar. Support native coefficients
and existing generic-number overloads without replacing binary jet
closure expressions. Keep the existing compound += and *= incremental
semantics, document their distinction from eager arithmetic and reject
an empty prefix before accessing its last coefficient.

DP/MP128 regression covers named operations and operators, both operand
orders, exact independent coefficients through cubic order, zero scalar,
degree-zero inputs, preservation of input and precision, uncertain
scalar multiplication, approximate generic arithmetic, streamed compound
updates and empty-input rejection. No existing tests removed. Downstream
ProcedureDetail exclusions remain for the Function gate; Python parity
and tutorials remain separate increments. No Gitlinks, workflows, local
build or apply-format changes.

## 2026-12-19 — EOP-20: Python Series and dynamic differential operations

EOP-19 5636192 passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
The pinned Numeric define_transcendental helper already exports the
smooth unary functions and signed pow, while define_arithmetic and
mixed arithmetic export Python binary operators. It does not expose
strict Min/Max/Abs for differential objects. Add a reusable local
binding helper for these operations, including native and generic
scalar operands in either order and Python's abs protocol. Apply it
to the two dynamic differential families. The underlying C++ branch
semantics and numerical algorithms remain unchanged.

Complete the four lazy Series bindings with nul, pos, neg, hlf, sqr,
signed pow and abs factories; retain reciprocal and add rec alias.
Use a wide loop index for coefficients to avoid unsigned DegreeType
wraparound at the largest degree. Test independent exact coefficients
including zero and negative powers, strict Abs domains, cached prefix
length and both DP/MP approximate/validated families. Test differential
branch selection with nontrivial gradient and curvature, both operand
orders and generic/native constants, exact ties and uncertain centres.
No previous tests removed. FiniteSeries uses a C++ compile-time degree;
its Python exposure policy, Graded and fixed differential bindings and
tutorials remain separate increments. No Gitlinks, workflows, local
build or apply-format changes.

## 2026-12-19 — EOP-21: scalar Graded bindings in Python

EOP-20 58ea9cf passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Expose Graded for DP/MP bounds and approximations in a separate
binding translation unit. Provide typed coefficient construction,
constant/variable factories, empty prefixes at explicit precision,
checked indexing, coefficient copies, append and precision access.
Expose all unary elementary operations, signed powers, binary arithmetic,
strict lattice selection, native/generic scalar arithmetic in both
orders, sincos and antiderivative. Python operators and module functions
return complete jets; do not bind C++ closure expressions or incremental
compound operators as Python arithmetic. Explicit append_<operation>
methods invoke the one-coefficient C++ recurrences instead. Check
lengths, precision, exhaustion and index bounds at the Python boundary.
Reserve the maximum DegreeType degree in Python to avoid wraparound in
existing C++ inclusive loops; this is a binding boundary limitation.

Test four scalar families with independent exact coefficients, eager and
streamed computation, signed power, mixed operations, degree zero,
nonlinear elementary functions, integration, copy independence, invalid
inputs and strict branch rejection without mutation. No previous tests
removed. Graded<Differential<X>> is not exposed by this scalar binding;
fixed differential bindings, FiniteSeries policy and tutorial alignment
remain open. No Gitlinks, workflows, local build or apply-format changes.

## 2026-12-19 — EOP-22: portable Graded unary binding capture

EOP-21 d127828 failed Clang builds on Ubuntu and macOS and the GCC
Debug Python tests on both Ubuntu architectures. Sanitizers and Coverage
passed; GCC and MSVC Release passed, MSVC Debug still running at this
checkpoint. The maintainer supplied the AppleClang diagnostic: eight
-Werror,-Wunused-lambda-capture errors at graded_submodule.cpp:103,
for Sin and Cos across the four scalar families. Their specialized eager
branch computes sincos directly, not through the captured operation.
Explicitly consume the capture in that branch; preserve the optimized
combined recurrence and the captured operation in the other branches.
No change to the incremental dispatch, numerical algorithms, bindings
API, tests, Gitlinks or workflows. The GCC Python failure is a separate
unresolved issue: detailed pytest output is unavailable via the
connector. No local build or apply-format run. Fixed differential
bindings remain deferred until the Graded binding gate is restored.

## 2026-12-19 — EOP-23: focused Python binding smoke tests

EOP-22 2907cf1 restored every Clang build: all seven Release jobs,
Coverage and Sanitizers pass (11/18 functional jobs). The seven
platform Debug jobs fail at Python tests, not C++ compilation.
The maintainer's pytest log identifies the actual Python error:
from pyariadne_algebra import * shadows builtins.range with the
polynomial range overload; range(len(a)) therefore raises TypeError.
Use builtins.range explicitly. At the maintainer's direction, simplify
the recent Series, Graded and dynamic differential Python tests to
binding smoke tests rather than reproducing the numerical C++ suite.
Exercise all four scalar families, Series factories, Graded unary
entry points, representative eager/mixed/incremental operations,
return types, shape, indexing, a simple power coefficient and Python
exception translation. Retain the original basic API tests. Detailed
numerical, interval and higher-order checks remain in the untouched
C++ tests. No production code, Gitlinks, workflows or apply-format
changes. The fixed-order differential binding work remains gated on CI.

## 2026-12-19 — EOP-24: fixed-order scalar differential Python bindings

EOP-23 9ea9888 passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Expose FirstDifferential, SecondDifferential, UnivariateFirstDifferential
and UnivariateSecondDifferential for DP/MP bounds and approximations.
Split multivariate and univariate binding instantiations into separate
translation units. Share the existing lattice helper with dynamic
jets; export elementary and mixed arithmetic, signed powers, factories,
value/gradient and available Hessian access, composition and typed
constructors. Keep the explicit half_hessian convention of C++
three-argument second-order constructors. Register univariate classes
before multivariate composition overloads. Check indices at the boundary.

The C++ FirstDifferential constant/variable factories formerly constructed
r(as) without a coefficient characteristic, preventing instantiation
for non-default-constructible MP coefficients. Initialize with nul(c)
or nul(v) instead, preserving precision and zero gradient. Add focused
C++ factory regressions at DP and MP128 for bounds and approximation.
Python smoke tests exercise four families, two orders, constructors,
representative dispatch, derivative access and exception translation;
no duplication of C++ numerical tests. Fixed vector specializations and
Graded<Differential<X>> require separate audit, FiniteSeries policy and
tutorials remain open. No Gitlinks, workflows, local build or apply-format
changes.

## 2026-12-19 — EOP-25: total fixed differential multi-index access

EOP-24 168f4ff passed Coverage and Sanitizers (4/18 functional jobs),
but all 14 platform builds failed. The maintainer's AppleClang log
identifies eight -Wreturn-type errors at fixed_differential.hpp:300
and :782, instantiated by the new Python MultiIndex accessors for
both fixed multivariate orders and four scalar families. Replace
assert-only invalid-index paths with explicit std::out_of_range
and use bounded scans for quadratic indices. All control paths now
return a reference or throw; dimension and degree checks remain
active even in Release. Preserve valid-index reference semantics,
including the existing stored half-Hessian entry for mixed indices;
this commit does not redefine the mixed Taylor coefficient convention.

Add DP/MP128 C++ regression for constant, linear, pure quadratic,
mixed stored entries, invalid dimension and degree. Python receives
only a representative indexing/exception smoke check. No existing
tests removed, no warning suppression, no Gitlinks or workflows
changed. Other compiler diagnostics not available; full functional
gate remains pending. No local build or apply-format.

## 2026-12-19 — EOP-26: fixed differential vectors

EOP-25 3b02408 passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Audit the public Vector<FirstDifferential<X>> and Vector<SecondDifferential<X>>
specializations: they expose value and Jacobian and are useful in Python
alongside the dynamic vector representation. Expose both fixed vector
families for DP/MP bounds and approximations, with precision-aware empty
and sized constructors, list construction, checked component copies and
replacement, shape and degree, value/Jacobian and independent variables.
Do not add vector arithmetic or composition not implemented in the fixed
vector C++ API. Fix the second-order vector degree (was incorrectly one),
the first-order vector constructor characteristics, both value() methods
constructing coefficients without precision, and both const-qualified
mutating set() methods. Add targeted C++ vector regressions for DP/MP
bounds, including empty vectors, and compact Python binding smoke tests.

FiniteSeries is a C++ compile-time storage choice; the Python lazy Series
already provides a runtime-length coefficient prefix with the same unary
operations. Do not generate arbitrary degree-specific Python classes.
Composite Graded<Differential<X>> is not equivalent to scalar Graded and
needs a separate audit of supported recurrences before exposing it.
No Gitlinks, workflows, local build or apply-format changes.

## 2026-12-19 — EOP-27: smooth branches of nested differential Graded jets

EOP-26 11eddc6 has 16/18 functional jobs passed at preparation;
Windows ARM Debug and Release remain in progress. No functional failure
observed. Inspect downstream Function: src/procedure.cpp explicitly
instantiates Graded<Differential<FloatDPBounds>> execution, and
ProcedureDetail still contains rejection branches for Graded operations.
The nested representation has a concrete downstream use, rather than
being a purely hypothetical combination of templates. Its scalar centre
is a Differential value, not an ordered scalar itself. Graded local
Min/Max/Abs must compare that inner scalar centre and retain the whole
selected nested jet. Introduce a dedicated branch-centre overload for
Differential<X>; leave the ordinary scalar path and the conservative
positive-power convolution fallback unchanged. Test exact independent
nested coefficients, preservation of inner derivatives and precision,
generic constant lifting, incremental selection and uncertain/tied centre
rejection in C++ at DP/MP128. No Python binding or numerical test
replication in Python; expose a nested representation only after auditing
its complete supported API. Function procedure dispatch remains a
separate downstream gate. No Gitlinks, workflows, local build or
apply-format changes.

## 2026-12-19 — EOP-28: nested Graded elementary recurrence audit

EOP-27 dcd7c6f passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Audit the nested Graded<Differential<Bounds<F>>> coefficient algebra
used by Function procedure execution. Add a dedicated C++ regression
at DP and MP128, using the independent expansion of f(c+s+t) with
inner and outer degree two. Compare all nine coefficients against the
binomial expansion of analytic Taylor coefficients through total
order four, preserving inner degree, shape and precision. Cover the
unary smooth elementary recurrences, signed powers at regular and
zero centres, binary Add/Sub/Mul/Div, generic mixed arithmetic, sincos
and time integration preserving the inner derivative. Use explicit
analytic coefficients rather than a second invocation of Series or
of the same Graded implementation as the oracle. Constant values of
acos(0) and log(2) use validated scalar references; check intersection
and tight difference enclosures. EOP-27 already tests nested strict
branches and ambiguous-centre rejection. No existing tests changed.

This increment is a regression audit, not a claim that the composite
API already passes compilation or numerical tests. Leave production
code unchanged pending the actual CI result. In particular retain the
conservative nonnegative power fallback for unproved nonzero centres.
Do not add a Python nested Graded class until the C++ contract passes
and its user-facing role is settled; keep detailed tests in C++.
No Gitlinks, workflows, local build or apply-format changes.

## 2026-12-19 — EOP-29: nested differential Graded Python bindings

EOP-28 4099807 passed all five functional workflows (18/18 jobs),
including the independent mixed Taylor coefficient audit. Format
remains deferred to the maintainer's Algebra checkpoint. The nested
Graded<Differential<X>> type is useful for time jets carrying parameter
derivatives; expose it for all four scalar families alongside scalar
Graded. Move the shared binding implementation into graded-utilities.hpp
and instantiate nested classes in a separate translation unit to avoid
concentrating template instantiations. Retain the scalar names and API.
Nested classes use the DifferentialGraded suffix; empty construction
requires argument size, coefficient degree and precision. The outer
jet degree remains independent of the inner coefficient degree.
Compare full coefficient characteristics for construction, mutation,
recurrences and native mixed operations. Generic-number dispatch,
eager operators and explicit incremental methods retain the existing
binding semantics. Add a compact Python interface smoke test; the
validated numerical regression remains in C++. No production numerical
algorithm, prior tests, Gitlinks, workflows, local build or apply-format
changes. Approximate nested instantiations are exercised by the binding
build and smoke test, not by a duplicate numerical regression.

## 2026-12-19 — EOP-30: elementary algebra tutorials

EOP-29 3464127 passed all five functional workflows (18/18 jobs);
Format remains deferred to the maintainer's Algebra checkpoint.
Extend the existing C++ and Python tutorials with matching examples of
signed integer powers, lazy Series and finite prefixes, strict local
branch selection and rejection at a cusp, inverse circular functions,
fixed first/second univariate and multivariate differentials, fixed
vector Jacobians, scalar Graded time jets and time jets carrying
parameter derivatives. C++ shows compile-time FiniteSeries storage and
incremental compute/antidifferentiate; Python uses runtime Series
prefixes and contrasts eager operations with explicit append methods.
Keep examples illustrative, not a second numerical regression suite.
Use DP bounds for these additions, alongside existing DP/MP and
approximate/validated examples in the tutorial. No production code,
previous tests, Gitlinks or workflows changed. No local tutorial run
or apply-format; CI and the final Algebra audit remain required.

## 2026-12-19 — EOP-31: certified centred normed trigonometric composition

EOP-30 2502fa4 passed all five functional workflows (18/18 jobs).
The C++ build/check and Python tutorial checks also passed on each of
the seven Release platform jobs. Format remains deferred.
The final audit found a concrete flaw in the legacy normed Sin/Cos:
range reduction about n*pi does not centre the reduced argument at
zero, but the truncation bound uses only the original radius about
its average. In particular a nonzero singleton gets zero estimated
remainder despite a nonzero Taylor displacement. Replace these two
paths with the existing certified centred elementary composition
kernel: expand at the actual average and enclose the order-20 Taylor
coefficient on the full argument range. Tan inherits the corrected
sine/cosine enclosures through its existing quotient path.
This replaces the legacy adaptive trigonometric degree selection with
the common fixed-order path; it is a correctness-first change, not a
claim of achieving the old tolerance or performance for wide ranges.
Concrete Function model performance and singular domains remain for
its downstream gate. Add DP/MP128 pointwise validated tests with
nonzero singleton and narrow intervals, displaced positive/negative
centres, both endpoints and MP256 scalar references, requiring
containment and tight error. Keep previous tests unchanged.
The audit also identified a separate PrototypeCharacteristics equality
stub, not an elementary operation, and legacy normed rec/sqrt/log/exp
and generic composition code requiring further review; do not claim
full gate closure yet. No Python, Gitlinks, workflows, local build
or apply-format changes.


## 2026-12-21 — EOP-77: certified normalized reciprocal and logarithm composition

Algebra 1c9fb59 passed all six workflows after propagation of Numeric
c0d6010 through Interval cc25a89. EOP-31 sine/cosine tests are preserved.
Resume the static audit recorded at plan 0.173. For reciprocal set
 y=1-x/a; the retained geometric terms all have coefficient +1. For
logarithm set y=x/a-1; the kth coefficient is (-1)^(k+1)/k. Use d as
the first omitted degree for both, so the last retained degree is d-1.
The previous leading signs and degree conventions did not agree with
these identities. At zero radius, evaluate the native scalar enclosure
at the centre; no degree search or logarithm of zero.

For finite r>=0 with r<|a| (rec) or r<a (log), take rho=RU(r/|a|)
and gap=RD(1-rho)>0. Outward bounds are RU(RU(rho^d)/gap) for the
normalized reciprocal and that quantity divided upward by a downward
conversion of d for log. The reciprocal ball is added before dividing
by a, preserving the original normalized tolerance convention. Find a
certified acceptable d by exponential search and bisection, not by
rounding an uncertain logarithmic estimate to an integer. A zero
sweeping threshold selects the same 2^-52 default hint as the legacy
TaylorModel no-hint case; it is not a demand for a zero infinite-series
remainder. Negative/nonfinite hints are rejected. If rho rounds to one
or the hint cannot be attained within the representable DegreeType
budget, use the scalar centre plus a validated full-range difference
ball. This is safe but deliberately does not promise the hint or
nonconstant model quality near a pole. No change to scalar kernels.

Extend the existing pointwise validated probe without replacing any
previous assertions. DP/MP128, 256-bit reciprocal arithmetic reference
and an independent 96-term outward atanh series for log on [1/2,3],
with exact 2^-190 tail radius (log(1) treated exactly). Test both signs
of reciprocal centre, endpoints and centre, radii including zero, both
signs of displacement, positive and zero hints, accuracy, singleton
agreement, degree-budget fallback and rejected domains. The oracle
uses Numeric basic arithmetic, not Numeric log or the normed series;
no claim of independent implementation of all arithmetic. No native
build/test performed locally. Function concrete model instantiations
remain a downstream gate; resource extremes of native scalar arithmetic
are not addressed here. No Gitlinks, workflows, Python or apply-format
changes. Sqrt, generic composition, Exp, Tan and remaining Algebra audit
are separate increments; no propagation beyond Algebra.


## 2026-12-21 — EOP-78: certified normalized square-root composition

EOP-77 14312a8 passed all five functional workflows; Format failed and
remains deferred to the maintainer's Algebra checkpoint. The old Sqrt
Horner loop inserted the leading coefficient twice and failed on zero
radius through logarithmic degree selection. Repair with the shared
outward geometric degree selection from EOP-77. For c_k=binom(1/2,k),
|c_1|=1/2 and |c_(k+1)|/|c_k|=(k-1/2)/(k+1)<=k/(k+1), hence
|c_k|<=1/(2*k) by induction. With rho=RU(r/a)<1 and d the first omitted
degree, sum_{k>=d}|c_k|rho^k <= rho^d/(2*d*(1-rho)) <=
rho^d/(d*(1-rho)). Use the latter conservative outward bound and retain
exactly degrees 0,...,d-1; multiply by the scalar sqrt(a) enclosure only
after adding the normalized tail ball. The hint is normalized as before,
not an absolute guarantee on the final scaled model. The geometric
helper's boolean name now describes division by degree, with no change
to the Rec or Log arithmetic. At zero radius, evaluate the native scalar
sqrt, including sqrt(0). Reject ranges with a-r<0. At a=r>0, where a
smooth Taylor certificate is unavailable, use the existing full-range
difference ball; also use it when the degree budget is exceeded or rho
rounds to one. This deliberately sacrifices tightness and nonconstant
model information but preserves enclosure on the closed domain. No
singular derivative evaluation at zero; no scalar kernel changes.

Extend the existing pointwise probe with scalar multiplication. Add
DP/MP128 tests over displaced points, multiple centres/radii/hints,
zero radius, d=1, near-zero positive degree-budget fallback, domain
boundary and negative-range rejection. Independent containment oracle:
for v>=0, l<=sqrt(v)<=u iff u>=0, u^2>=v and l<=0 or l^2<=v. Lift
dyadic endpoints to MP256 and use directed squaring (not sqrt) for the
inclusion proof. Native scalar sqrt is used separately for tightness,
singleton agreement and full-range fallback comparison. No prior tests
removed or weakened. Native compilation and CI pending; concrete
Function models, extreme scalar arithmetic resource limits and general
performance are not established by this probe. No Gitlinks, workflows,
Python or apply-format changes. Next: generic composition, Exp, Tan and
remaining Algebra audit before propagation to Geometry.


## 2026-12-21 — EOP-79: certified centred generic analytic composition

EOP-78 d821877 passed all five functional workflows; Format failed and
remains deferred. The legacy _compose dispatcher calls _compose3,
whose centre series was evaluated at tm rather than tm-c. Even an
exact quadratic at a displaced centre could therefore violate inclusion
with a zero certified remainder. Replace this path with the standard
Taylor formula retaining orders 0,...,19, using the order-20 coefficient
enclosure on the hull of the full argument range and centre and
multiplying its magnitude by the twentieth power of the maximum
absolute displacement. Horner uses tm-c. This requires a valid interval
series derivative enclosure, not monotonicity of that derivative.
Use tm.create() and its native error ball; remove the obsolete fixed
warning threshold (not an accuracy certificate). Check finite ordered
range, centre value and remainder coefficient; reject nonfinite
remainder bounds rather than silently certify a NaN. A singleton at
the centre uses just its scalar coefficient, so singular higher
derivatives are not evaluated unnecessarily. The existing AnalyticFunction
series interface is DP-only; no new MP generic API or precision
conversion is introduced. The older non-dispatched _compose1 and
_compose2 helpers are unchanged; their contract and downstream usage
remain for review. Function's separate TaylorModel compose implementation
is not changed by this increment and requires its own downstream audit.

Instantiate the actual constrained _compose3 and _compose dispatcher
on the existing DP pointwise probe (explicit test-only normed trait).
Test exact quadratic evaluation with displaced centres, both signs of
argument displacement and zero radius; check both endpoints equal
independent exact dyadic multiplication. Test sine/cosine across
extrema and narrow/wider ranges with MP256 scalar enclosures and
accuracy checks, and singleton sqrt(0) without higher derivatives.
These tests exercise the centered dispatch, not the separate normed
Sin/Cos entry points. No previous test assertions changed. No local
native build, Gitlink, workflow, Python or apply-format changes.
Next: Exp, Tan and remaining Algebra audit before Geometry.


## 2026-12-21 — EOP-80: certified exponential range scaling

The EOP-79 functional CI had Ubuntu, macOS, Coverage and Sanitizers
success at preparation; Windows three jobs passed, ARM Debug still
running. Format remains deferred. The old exponential path normalized
x-a by 2^s but multiplied the radius by 2^s, then used a degree search
without a representable-degree bound. Set scale=2^s>=r and rho=RU(r/scale)
<=1, retaining the normalized exponential's degrees 0,...,d-1 with
remainder <= exp(rho)*rho^d/d! < 3*rho^d/d!. Accumulate rho^d/d! upward
using a downward scalar conversion of d. Horner uses the same normalized
displacement. Zero radius is a direct native scalar evaluation; zero
hint uses 2^-52. Reject negative/nonfinite hints for nonconstant input
and invalid centre/radius. Use the existing DegreeType limit for the
outer polynomial budget (not a bound on the final multivariate model's
degree); cap both scaling and the first omitted order, with a conservative
constant-range fallback if the budget or arithmetic progress is exhausted.
The fallback requires finite upper scalar exp enclosure, otherwise throws
explicitly. It preserves inclusion but not tolerance or dependence.
Multiply by exp(a/scale) before squaring so the identity
exp(x)=[exp(a/scale)*exp((x-a)/scale)]^scale avoids separately forming
exp(x-a) and exp(a), which can overflow and underflow even if their
product is finite. Validated scalar and model operations must account for
all arithmetic errors. The normalized hint is not a guarantee of absolute
final error; near representational limits or with wide input polynomials,
concrete model tightness, resource use and overflow remain downstream
checks. No scalar Numeric change.

Add DP/MP128 pointwise regressions, including zero/positive hints,
singletons, no scaling and powers-of-two scaling, both displacement signs,
d=1, invalid hint, and large negative-centre range fallback. The independent
MP256 oracle evaluates a 64-term outward Taylor series at p/8, adds the
rigorous 2^-190 tail radius (3/64! < 2^-190), then squares three times;
exp(0) is exact. Native scalar exp used separately for tightness and
singleton/fallback checks. No previous assertions changed. No local C++
build, Gitlinks, workflows, Python or apply-format changes. Next Tan and
remaining Algebra audit before propagation to Geometry.


## 2026-12-21 — EOP-81: certified normed tangent on pole-free branches

EOP-80 87722d4 passed all five functional workflows; Format failed and
remains deferred. The old normed Tan path computed sin(x)*rec(cos(x)).
Even on a pole-free argument interval the enclosure of the composed
cosine model can lose separation from zero. Certify the domain directly
with Numeric's interval tangent, whose critical-sector mask tests for
odd multiples of pi/2. Reject invalid centre/radius and any nonfinite or
unordered scalar image (a pole, unresolved reduction or unbounded
scalar enclosure); this is a conservative certificate, not a claim
that every rejected range contains a pole. Singletons use the scalar
image directly without singular high-order derivatives.

For a finite pole-free range, the Series<Tan> recurrence follows
t'=1+t^2, so the interval order-20 coefficient encloses the normalized
derivative over the full argument range. Use degrees 0,...,19 at the
actual centre and bound the remainder by mag(C20)*mag(range-centre)^20.
Use outward arithmetic and check coefficient and remainder finiteness.
If the remainder is not finite or is at least mag(tan(range)), or a
centre coefficient is not finite and ordered, retain the validated
constant scalar image. This sacrifices dependence and does not promise
the model's tolerance near a pole. The comparison to image magnitude
is a conservative usefulness heuristic, not a new domain condition.
No scalar kernel or generic Series recurrence changes.

Add DP/MP128 pointwise regressions, with MP256 sine/cosine division
as a reference independent of the tangent recurrence, native scalar
tangent for tightness and singleton equality, exact scalar-range fallback
on both sides of positive/negative poles, rejection across single and
multiple poles and negative radius. Previous assertions unchanged.
No local native build, performance benchmark, Gitlinks, workflows,
Python or apply-format changes. Concrete Function model instantiations
and performance still require downstream audit. Next: review remaining
normed operations and legacy composition helpers before Algebra gate.


## 2026-12-21 — EOP-82: certified hyperbolic tangent without exponential overflow

EOP-81 6f34f1a: Ubuntu, macOS, Coverage and Sanitizers passed at
preparation; both Windows Release jobs passed, Debug jobs running.
Format remains deferred. The old normed Tanh formula formed exp(2*x)
and then divided by exp(2*x)+1. Positive large arguments can overflow
although tanh is bounded; a model denominator may also lose separation
from zero through overestimation. Use the existing Series<Tanh>
recurrence t'=1-t^2, with the order-20 interval coefficient on the
full argument range and centred Horner through degree 19. Check
finite centre, nonnegative finite radius and finite ordered image.
Use Numeric's monotone tanh enclosure for singleton evaluation,
scalar-resolution saturation near +/-1, unbounded rounded endpoints,
nonfinite coefficients/remainder or remainder at least the scalar
image width. The width comparison is a usefulness heuristic, not a
claim of optimality or a tolerance guarantee. The constant enclosure
preserves inclusion but loses nonconstant dependence. No exponential
quotient or reciprocal of a composed model is used. No change to
the scalar or Series kernels, or to the separate Function validated
TaylorModel Tanh override.

Add DP/MP128 pointwise tests with independent MP256 reference
(1-exp(-2*abs(p)))/(1+exp(-2*abs(p))), odd reflection and exact zero,
tightness and singleton equality on moderate centres. At |p|>=1008,
0<1-tanh(|p|)<2^(1-2*|p|)<2^-256, so the adjacent MP256 interval
at one (reflected for negative arguments) is an analytic saturation
oracle, independent even of the exponential kernel. Cover positive
and negative 1024 singletons and narrow intervals, a wide interval
crossing zero and invalid radius. All previous assertions preserved.
No native local build, performance benchmark, Gitlinks, workflows,
Python or apply-format changes. Concrete Function model dispatch,
including its own Tanh override, remains a downstream gate. Continue
audit of remaining elementary compositions and legacy helpers before
closing Algebra; no Geometry propagation yet.


## 2026-12-21 — EOP-83: consolidate legacy analytic composition certificates

EOP-82 f0705bd passed all five functional workflows; Format failed and
remains deferred. Audit the legacy free _compose1 and _compose2 helpers.
Organization code search did not identify an active caller outside the
Algebra header in the inspected source results; the index lagged current
HEAD, and the reported Function taylor_model.tpl.hpp hit was not present
as an invocation in the fetched revision. This is not a proof of absence
of external callers. Retain the helper signatures and the existing
error_bound overloads rather than delete compatibility surface. Function's
separate compose implementation remains outside this increment.

Route _compose1, _compose2 and _compose3 through one DP certified
analytic kernel parameterized by first omitted order and compile-time
sweeping policy. Retain orders 0,...,17 for _compose1 (formerly an
interval-valued order-18 Taylor remainder term), 0,...,20 for _compose2
(formerly a difference of order-20 coefficients in its remainder), and
0,...,19 for _compose3. The common constant remainder uses the interval
coefficient at the first omitted order times the maximum displacement
raised to that order, on the hull including the centre. This is a
Taylor certificate subject to the generator enclosing the derivative
on the complete hull. All centre coefficients and the remainder must
be finite and ordered. Use tm.create() and the native error ball;
remove the legacy accuracy_ptr construction and warning-only fixed
threshold. Retain explicit res.sweep(eps) after each Horner step in the
two legacy wrappers, not in _compose3. A singleton uses its scalar
value directly, with no derivative evaluation or sweeping. This changes
the legacy remainder representation and _compose2 derivative order,
not the public call signatures. It does not certify the requested eps
as a bound on the total approximation error, nor introduce an MP
AnalyticFunction interface. Do not silently remove the unused helpers.

Add DP pointwise regressions of both legacy entries: exact displaced
quadratics, sine/cosine against independent MP256 scalar enclosures,
zero singleton sqrt, and rejection of a pole-crossing tangent domain.
Record the number of sweeping calls and passed threshold in the
pointwise probe (which has no polynomial coefficients to discard).
Actual model sweeping semantics and performance remain downstream
checks. Preserve all earlier assertions. No Gitlinks, workflows,
Python, local native build, benchmark or apply-format changes. Next:
audit the remaining normed elementary paths and graded traits before
the Algebra gate; no Geometry propagation yet.


## 2026-12-21 — EOP-84: finite certified shared elementary composition

EOP-83 3bd4124 passed all five functional workflows; Format failed and
remains deferred. Audit the shared normed Sin, Cos, Asin, Acos, Atan,
Sigmoid and Softplus path. It previously evaluated order-20 derivatives
even for singletons, did not validate the normed centre/radius, and
could add a nonfinite or excessively wide remainder. Validate finite
centre and nonnegative finite radius before forming the outward range.
Retain strict inverse-circular domain rejection and the closed-endpoint
scalar fallback. Obtain a finite ordered validated scalar image; reject
if unavailable. A singleton uses this image directly, without higher
derivatives. For rounded unbounded ranges with a finite scalar image,
use the image directly. For regular ranges, generate the derivative
coefficients incrementally, checking each for finite ordered endpoints.
Accumulate the outward remainder bound by multiplying its coefficient
magnitude by the displacement radius twenty times, rather than forming
a possibly overflowing radius power first. For radius >=1 a partial
bound at least the scalar image width can never decrease; stop and
return the image. Fall back on nonfinite certificates or a final bound
at least the image width, and also check all centre coefficients before
Horner. This width comparison is a usefulness heuristic; the constant
image sacrifices dependence and does not guarantee the tolerance.
No change to the scalar kernels or Series recurrence formulas. No
claim of complete exception/resource coverage of arbitrary generators.

Add DP/MP128 pointwise regressions for all seven operators, including
singleton equality, negative radius rejection, large centres for the
unrestricted operators, wide-range constant fallback for the five
unrestricted operators, and near-endpoint strictly interior Asin/Acos
ranges. Use MP256 scalar references for containment of fallback images;
these share Numeric's kernels but not the algebraic composition.
Earlier independent mathematical oracles and narrow-range assertions
remain unchanged. The additional image evaluation and changed remainder
arithmetic require downstream concrete-model and performance checks.
No native local build, benchmark, Gitlinks, workflows, Python or
apply-format changes. The graded concept/characteristics audit is a
separate increment. No Geometry propagation yet.


## 2026-12-21 — EOP-84 follow-up: diagnose anomalous test_algebra runtime

The maintainer reported macOS test_algebra passing in 426.17 seconds and
provided full-mode progress ending at the RUN notification for case 11,
"certified elementary singleton and wide-range composition". GitHub
workflow metadata independently shows the preceding EOP-83 macOS Debug
C++ test step (50877974574) taking 5 seconds and the EOP-84 step
(50883476266) taking 397 seconds, a substantial regression. These are
step durations, not an isolated operation benchmark; the exact slow
scalar or composition operation has not been measured. At preparation,
EOP-84 macOS was green, Format failed and the other functional workflows
were still running. Suspend EOP-85 and all downstream propagation.

The last case used CaseScope, which redirects the console streams and
can buffer the live CHECK messages until the end of the case. Remove
that redirection only for this case. Add live notes and measured elapsed
time diagnostics for composition, native scalar reference/image and
MP256 oracle calls, labelled by operator, precision and domain category;
inspect each relevant centre/point. Preserve every assertion, input,
loop, precision and oracle call, including extreme and near-endpoint
cases. No production code change, time-based pass/fail criterion, test
reduction, dependency or workflow modification. This is diagnostic
instrumentation, not a performance fix. Direct full-mode execution of
test_algebra will expose the exact stage; no native build or timing
was possible locally. Publish this narrow follow-up to the affected
increment even while its remaining CI is running, rather than proceed
to the next functional increment. Require measured attribution and a
verified fix before resuming the Algebra gate.


## 2026-12-21 — EOP-85: distinguish graded and normed composition contracts

The maintainer confirmed the local runtime recovery after propagation of
the bounded FloatMP double-angle reconstruction (Algebra a9ec937).
All five functional workflows passed: macOS 50893419276, Ubuntu
50893419218, Windows 50893419157, Coverage 50893419231, Sanitizers
50893419268; Format 50893419153 failed as expected before the maintainer
checkpoint. The macOS Debug C++ test step took 7 seconds, versus 397 s
at EOP-84 cd41ef4 and 5 s at EOP-83. These are aggregate CI durations,
not per-operation benchmark results. Numeric cleanup 1b383b6 and Interval
d98f53e are both six-workflow green. Resume the Algebra campaign; retain
all wide-range regressions and diagnostic timings.

AGradedAlgebra erroneously tested IsNormedAlgebra. Correct the predicate
and explicitly opt in dynamic multivariate Differential<X> when its
NumericType agrees with X, and UnivariateDifferential<X>. The contract
of this particular trait is fixed-degree, whole-jet series composition,
not merely having a degree() member. Incremental Graded<A> updates or
appends individual coefficients and cannot be passed to the generic
Horner implementation; fixed first/second jets retain their own finite
composition APIs. Retain the prior generic Horner protocol for external
types that explicitly opt into the graded trait. For the native dynamic
jets route the free Series compose entry through the existing native
composition algorithms instead of subtracting an interval centre from
itself. No changes to the normed trait or the normed numerical kernels.

The native univariate composition previously const_cast the inner
constant coefficient, temporarily overwriting the caller's object. This
is unsafe for genuinely const inputs, aliasing of outer and inner jets,
exceptions and concurrent readers. Form the displacement in a local
copy and preserve the original operands. Retain truncation at the
minimum available degree and existing Horner coefficient convention.
This does not change the separate multivariate vector composition
implementation; its const_cast paths warrant their own audit.

DP/MP128 compile-time positive and negative trait checks; runtime
composition of degree 0,1,2,4 jets at exact zero, exact nonzero and
interval-valued centres using analytic quadratic coefficient oracles.
Check degree, dimension, precision, both input operands unchanged,
structurally sparse zero, and self-aliasing in the native finite
univariate overload. All previous test source preserved by inverse
edits. No local native build, performance benchmark, Gitlinks,
workflows, Python or apply-format changes. Next inspect remaining
characteristics/const-correctness issues before the Algebra gate.
No Geometry propagation yet.


### EOP-85 follow-up: isolate explicit graded composition from the overload set

The maintainer provided the complete macOS AppleClang C++20 build log
for 1c8dd51: eight errors for DP/MP bounds at test_algebra.cpp:1098,
Ariadne::compose<U>(square,u). Explicit template argument U is also
substituted as the coefficient type of unrelated vector/differential
compose templates during overload resolution. This instantiates
Vector<Differential<U>> and SortedExpansion<MultiIndex,U,...>, whose
EqualityType requires an unsupported equality on UnivariateDifferential.
The error is not a failed numerical oracle or a missing equality
operator needed by the intended composition.

Expose the fixed-degree series dispatcher under the distinct name
compose_graded, with the old deduced compose overload forwarding to
it. Explicit selection of the jet type uses compose_graded<A>, not
compose<A> in the heterogeneous overload set. Preserve native dispatch,
traits, local-copy univariate composition and the generic external
opt-in protocol. Do not invent equality for unsupported nested jets.
Exercise both explicitly selected dispatchers, both deduced qualified
compatibility overloads, and native univariate ADL against the same
independent quadratic coefficients, with all prior degree, precision,
interval centre, sparse zero, immutability and alias assertions intact.
No test weakened; inverse edits verified. At diagnosis macOS, Windows,
Coverage and Sanitizers failed, Format failed and Ubuntu was running.
No local native build, Gitlink, workflow, Python or apply-format changes.
Require CI before moving to the multivariate const-correctness audit.


### EOP-85 follow-up: explicitly typed degree regression inputs

The compose_graded follow-up 9a4b388 passed macOS (50897108286),
Ubuntu (50897108367), Coverage (50897108356) and Sanitizers
(50897108306). Windows (50897108321) failed: the maintainer supplied
MSVC C4244 at test_algebra.cpp:1078, elevated to C2220 by /WX.
The initializer list {0u,1u,2u,4u} deduces unsigned int, whereas
DegreeType is narrower on this platform. Construct the four list
elements explicitly as DegreeType, retaining the exact same degrees,
loops, assertions and mathematical oracles. No warning suppression,
production code change or dependency change. Format remains deferred.
No native local build; verify all functional workflows on the new SHA
before advancing. No apply-format or Geometry propagation.


## 2026-12-21 — EOP-86: immutable multivariate composition and common vector path

EOP-85 final correction 0dff8d7 passed all five functional workflows:
Ubuntu 50900687594, macOS 50900687809, Windows 50900687478,
Coverage 50900687673, Sanitizers 50900687626. Format 50900687599
failed before the maintainer checkpoint. Resume the audit.

The scalar and static vector Differential::_compose overloads cast
away const on the inner vector, temporarily replacing its constant
coefficients. In addition to undefined behaviour for truly const
operands and data races, exceptions could leave the input altered;
aliasing the outer jet with the inner vector could erase outer constants
before evaluation. The public Vector::_compose separately looped over
scalar compose, mutating the inner vector once per output, and built the
result using the inner degree before changing individual element degrees,
leaving the vector's stored characteristics potentially inconsistent.
The static vector path assigned the untruncated result into a constrained
component before lowering its degree, potentially rejecting mixed degrees.

Form one local displacement vector with structural zeros only in
existing constant coefficients; preserve absent sparse constants. Both
scalar and vector paths use the existing _evaluate kernel, without
changing its degree-zero and dimension preconditions. For vector
composition, create the result directly with min(outer degree,inner
degree), truncate each computed component before restricted assignment,
and delegate the public Vector::_compose to the static Differential
vector path. All three entry points use one displacement implementation;
no change to the separate univariate-series Horner implementation.
The existing polynomial evaluation strategy is retained; no new
optimization or performance claim. The general Vector::set_degree
contract is not changed by this composition-specific fix.

New DP/MP128 independent polynomial coefficient checks for aliased
const inputs with non-singleton centres, both vector entry points and
scalar composition, mixed-degree truncation in both directions,
vector/element degree metadata and precision, sparse zero constants,
and exception paths with dimension or degree-zero violations. Verify
inputs unchanged after successful and rejected compositions. Existing
tests and assertions preserved by exact inverse edits. Native build and
CI pending; no local timing measurement, Gitlink, workflow, Python or
apply-format changes. Keep Geometry propagation and F3 suspended.


## 2026-12-22 — EOP-87: preserve vector differential degree characteristics

EOP-86 c0ce512 passed all five functional workflows: Coverage
50903463594, Windows 50903463550, Ubuntu 50903463627, Sanitizers
50903463649 and macOS 50903463820. Format 50903463759 failed before
the maintainer checkpoint. Reconcile plan 0.245 with the subsequent
EOP-85, its two corrections, and EOP-86 before resuming the audit.

Vector<Differential<X>>::set_degree changed each component but left
the UniformArray's stored degree unchanged. This affects degree(),
zero_element(), element_characteristics(), restricted assignment and
any operation relying on a uniform degree, including empty vectors.
Construct a replacement vector with the requested characteristics and
copy/resize each component before restricted assignment. Move-assign
the complete UniformArray, whose pinned Utility implementation updates
its characteristics; do not use its storage-only swap. A same-degree
request is a no-op. Preserve scalar Differential::set_degree semantics:
truncation discards higher coefficients, and raising the degree does
not recover them. This introduces a copy/allocation when the vector
degree changes; no performance improvement is claimed. No general
UniformArray changes, no change to the scalar truncation contract.

DP/MP128 regressions check the vector, component and zero-element degree,
coefficient precision, dimensions, interval constants, exact polynomial
coefficients, sparse zeros, lowering to degree zero, increasing degree
without restoring discarded terms, compatible assignment and empty
vectors. All earlier tests retained; verify both inverse edits. Native
build and CI are pending; no apply-format, Gitlinks or workflows
changed. No Geometry propagation or F3 activation.


## 2026-12-22 — EOP-88: Lie derivative degree and dimension contracts

EOP-87 cec048f passed all five functional workflows: macOS 51017441185,
Ubuntu 51017441227, Coverage 51017441136, Sanitizers 51017441276,
Windows 51017441159. Format 51017441261 failed before the maintainer
checkpoint.

The vector Lie derivative of df along dg used df.degree()-1 for
the result and temporary even if the field has lower degree. The
product/addition then truncates to the minimum degree, potentially
leaving component and vector characteristics inconsistent. Degree zero
also subtracts one from an unsigned degree; invalid dimensions were
not rejected before accessing field components.

Require matching argument sizes and a field result size equal to the
argument size of df. Construct the result at
min(max(df.degree()-1,0),dg.degree()) and match the existing scalar
degree-zero derivative convention. Reuse scalar derivative and product
instead of the duplicated differentiation loop. This is a contract
repair, not a performance optimization. DP/MP128 independent polynomial
oracles check exact coefficients, interval constant, sparse component,
both mixed-degree directions, degree-zero field and outer jet,
dimension rejection, characteristic consistency and input preservation.
All existing tests retained. No native build or apply-format performed.

Static normed audit resumed on the certified analytic path, geometric
Rec/Log/Sqrt tails, scaled Exp, Tan/Tanh and the shared elementary
kernel. No change to those algorithms in this increment; legacy DP
analytic overflow and the remaining vector assignment/degree contracts
still require targeted inspection and tests. Preserve the explicitly
tested degree-zero outer multivariate composition rejection from EOP-86.
No Gitlink, workflow, Geometry or F3 change.


## 2026-12-22 — EOP-89: differential vector expression assignment

EOP-88 2f29e9d passed all five functional workflows: macOS
51026584373, Ubuntu 51026584375, Sanitizers 51026584435, Coverage
51026584371 and Windows 51026584637. Format 51026584398 failed
before the maintainer checkpoint.

Vector<Differential<X>>::operator=(VectorExpression) resized the
destination before evaluating the source and assigned the components
through the unrestricted scalar base, retaining the old UniformArray
characteristics. A source subrange of the destination could also read
destroyed elements after shrinking. Materialize a complete replacement
using the source characteristics before moving its UniformArray into
the destination. Initialize the expression constructor's storage before
assigning components so exceptions do not leave unconstructed elements
for the destructor. Check the degree in set() and use the pinned
UniformArray::set contract for replacement. Keep the existing empty
expression rejection; no change to explicit empty-vector construction.
The materialization adds allocation/copy cost; no performance claim.

New DP/MP128 independent coefficient regressions cover changing the
argument size, degree and result size, sparse components, self-aliasing
subrange assignment, rejection of wrong-degree set and empty expression
assignment, compatible replacement and source preservation. Exact
inverse edits and candidate tree scope were checked. Existing tests
retained. Native build and new CI pending. No apply-format, dependency
or workflow changes. Continue the audit of component and vector
in-place arithmetic, then the remaining normed composition contracts.
Geometry propagation and F3 remain suspended.


## 2026-12-22 — EOP-90: jet-valued in-place vector arithmetic

EOP-89 e685afe passed all five functional workflows: Ubuntu
51027924891, macOS 51027924967, Coverage 51027924931, Sanitizers
51027924903 and Windows 51027924948. Format 51027924961 failed
before the maintainer checkpoint.

Restricted differential component assignment must preserve its
argument size, degree and comparable coefficient characteristics.
Explicitly forward restricted-component copy assignment to the
checked scalar assignment; route jet-valued compound arithmetic
through the same checked assignment of the computed result. A
lower-degree right operand cannot independently lower a component's
degree; a higher-degree operand can be truncated by scalar arithmetic
to the existing component degree.

For homogeneous whole-vector addition/subtraction and multiplication/
division by a jet, use the existing out-of-place vector operations
and replace the complete vector, adopting its result characteristics.
Explicit restricted-component overloads for scaling preserve the
source before replacement, including an operand aliased with the
destination. Empty vectors retain the characteristics of the result.
No new numerical arithmetic implementation or generic vector changes.
Other inherited mutation paths remain subject to audit; the historical
restricted-reference representation is not redesigned here.

DP/MP128 independent polynomial coefficient tests cover all four
jet-valued compound operators, checked component copy assignment,
mixed degrees, aliased vector scaling, empty vectors, incompatible
dimensions, precision and unchanged sources. Prior tests retained;
inverse edits and complete tree scope checked. No native build or
benchmark; the extra whole-vector materialization cost is not measured.
No apply-format, Gitlink or workflow changes. Continue residual
differential and normed composition audit before closing Algebra.
Geometry propagation and F3 remain suspended.


### EOP-90 follow-up: use the actual pinned Utility concept name

All five EOP-90 functional workflows failed (Windows 51029677884,
Sanitizers 51029677862, macOS 51029677903, Ubuntu 51029677953,
Coverage 51029677918); Format 51029677889 failed. The maintainer
provided the macOS ARM Release compiler diagnostic: undeclared
EqualityComparable in differential.hpp:546, reached from Bernstein,
monomial and Chebyshev polynomial translation units.

Verified the actual dependency chain from Algebra: Interval
d98f53e, Numeric 1b383b6, Foundation 6f8c411 and Utility 245c5fa.
The pinned utility/uniform_array.hpp declares EqualityComparible
(with an i), requiring operator== to return bool, and uses that
same concept for checked UniformArray::set. Use the actual spelling
in the restricted differential assignment. Do not rename the Utility
API, add a duplicate concept or weaken the coefficient-characteristics
check. Exact inverse edit verified; no other production changes,
no test modifications (all 124 EOP-90 regression lines preserved).
No native build, apply-format, Gitlink or workflow changes. Require
the new CI before continuing EOP-91. Geometry and F3 remain suspended.


## 2026-12-22 — EOP-91: avoid isolated displacement-power overflow

EOP-90 follow-up 4a18d1a passed all five functional workflows:
Coverage 51032599290, macOS 51032599395, Sanitizers 51032599423,
Ubuntu 51032599401 and Windows 51032599430. No Format run was
returned for that SHA in the observed workflow listing; Format
remains a maintainer checkpoint.

The common legacy DP analytic composition kernel formed rho^order
before multiplying by the magnitude of the omitted normalized
derivative. An isolated power can overflow even with an exactly
zero omitted coefficient: for Sqr on [-2^60,2^60], orders 18, 20
and 21 all overflow in DP, although the exact remainder is zero
and every squared value is finite. Accumulate the full majorant
from the derivative bound by repeated upward scalar multiplication,
as already done in the elementary composition kernel. Require a
finite displacement bound and reject a nonfinite accumulated
remainder; no change to the mathematical order, Horner coefficients,
domain contract or sweep policy. Preserve the existing exception
for a genuinely nonrepresentable certificate. No new fallback.

Add exact dyadic quadratic oracles at -2^60, 0 and 2^60 for all
three legacy entry points and the default dispatcher, including
unchanged sweep counts. Existing tests and their oracles retained;
exact inverse edits and tree scope checked. No native build or
benchmark; the CI must qualify this change. DenseDifferential is
still an audit item (including its legacy finite-Series interface);
no claim of completed dense support or API removal. Remaining
component mutation and normed contracts not closed. No apply-format,
Gitlink, workflow, Geometry propagation or F3 activation.


## 2026-12-22 — EOP-92: first qualification of legacy dense differential paths

EOP-91 4490a87 passed Sanitizers 51034953668, Windows 51034953919,
Ubuntu 51034953880, macOS 51034953687 and Coverage 51034953766.
No Format run was returned for the SHA.

Structural audit: DenseDifferential is not in the umbrella header,
explicit differential instantiations or prior differential tests.
Organization code search returned only its own header and this journal;
this is not proof of absence of external clients. The header calls
the removed MultiIndex::position member and a dead fac(j) expression.
Retain the API, rather than remove or replace it with a sparse wrapper.
Restore graded indexing with a combinatorial rank matching MultiIndex
increment order, with dimension and degree checks. Use the existing
numeric binomial implementation. Truncation copies the destination
prefix; scalar accumulation uses the overlapping prefix and leaves
higher destination terms unchanged. A degree-zero variable has only
its constant coefficient. Update legacy Series factories to the current
lazy constructors and use the inner jet degree for unlimited Series
composition. Explicit compute_composition rejects incompatible
dimensions or excessive requested degree before evaluation, retaining
local displacement and result storage for aliasing.

Include the dense header in the existing differential test target;
use Rational exact independent oracles for the graded coefficient
layout, truncation, both accumulation directions, quadratic series
composition, explicitly truncated output, aliasing, degree zero,
invalid contracts and reciprocal. Existing tests retained; inverse
edits checked. This is initial qualification of selected dense paths,
not a claim of full generic precision support, zero-argument support,
all evaluation/derivative paths or large-degree storage bounds.
No native build, benchmark, dependency, workflow or apply-format
change. Geometry and F3 remain suspended.


Pre-publication portability review: SizeType is std::size_t in the
pinned Utility, while Numeric bin has fixed-width overloads and
DegreeType is uint16_t. Select the uint64_t bin overload explicitly
for size/rank calculations and explicitly convert the bounded
Horner coefficient index (d-n) to DegreeType. These avoid depending
on platform typedef equivalence and implicit narrowing; no changes
to the candidate test blob or mathematical oracles. The inherited
large-degree binomial/storage limits are still outside this increment.


## 2026-12-22 — EOP-93: checked dense coefficient counts and ranks

EOP-92 7d72b78 passed Ubuntu 51067389520, macOS 51067389510,
Sanitizers 51067389635, Coverage 51067389569 and Windows
51067389423. No Format run returned for this SHA.

The pinned Numeric bin(uint64_t,uint64_t) requires n<63 and
multiplies before division. Its domain is insufficient even for
a small univariate degree-100 storage. Dense storage additionally
multiplies result count and allocator byte size without checked
arithmetic. MultiIndex::degree accumulates in uint16_t, so a
malformed large index can wrap to an apparently admissible degree.

Use one dense-local checked size/rank binomial kernel: symmetry,
gcd cancellation of each numerator/divisor pair, exact division of
the preceding coefficient, then checked multiplication. After
cancellation the remaining divisor divides the preceding binomial
coefficient since it is coprime to the remaining numerator.
Check addition and result-size multiplication, including byte size
before both allocating constructors. A zero result count returns
zero without computing a coefficient count. Validate the actual
index degree against the jet bound before narrow accumulation.
This intentionally replaces EOP-92's use of the limited Numeric
bin API for storage sizing, without modifying Numeric or Utility.
It does not guarantee allocation success for representable counts.

Add Rational regressions for exact counts including degree 100,
overflow in dimensions, result count, binomial and allocation
bytes, wrapped index rejection through const and mutable access,
and independent enumeration of every rank in a three-variable
degree-five jet. Prior tests retained; inverse edits checked.
No native build, performance claim, apply-format, Gitlink or
workflow change. Precision-parametric dense coefficients,
zero-argument arithmetic, gradient/derivative/evaluation
contracts and remaining normed paths are still open. Geometry
and F3 remain suspended.


## 2026-12-22 — EOP-94: coefficient prototypes in dense differential arithmetic

At candidate preparation EOP-93 ee73ca7 had macOS 51070374315,
Ubuntu 51070374260, Sanitizers 51070374451 and Windows 51070374208
successful; Coverage 51070374234 still running. Require the complete
functional gate before publication; no Format run returned.

The dense implementation constructed zero-filled outputs and Horner
temporaries through X(0), which is unsuitable for coefficient types
requiring explicit precision. Add an explicit coefficient prototype
constructor (zero-fill, not value-fill) and a zero_coefficient accessor,
using the existing create_zero helper. Preserve the legacy constructor
for coefficient types constructible from zero. Use the prototype in
constant and variable factories, negation, truncation, binary add/sub/mul
results and the existing lazy Series composition kernel. Binary results
derive their coefficient prototype from the operation on the input zeros;
Horner retains the inner jet prototype, as in the sparse path. Scalar
assignment uses the destination zero for the higher coefficients.
No duplicate numerical algorithm or sparse wrapper.

DP and MP128 regressions cover nonzero interval prototype zero-fill,
coefficient precision throughout storage, mixed degrees, negation,
sum/difference/product, independent exact quadratic composition and
reciprocal oracles, constant and variable factories, scalar assignment
and input preservation. Prior Rational and other tests retained; inverse
edits checked. This qualifies only the tested same-precision scalar
dense paths once CI succeeds. Mixed-precision coefficient mutation,
raw pointer construction, vector factories, differentiation/evaluation,
zero-argument arithmetic and remaining normed contracts remain open.
No native build, benchmark, apply-format, Gitlink or workflow changes.
Geometry and F3 remain suspended.


Publication gate: EOP-93 Coverage 51070374234 completed successfully
on both Linux and macOS. All five functional workflows now passed.
Publish the EOP-94 candidate without changing its source or test blobs.


## 2026-12-22 — EOP-95: checked dense gradient and calculus contracts

At candidate preparation EOP-94 fc12b2e had macOS 51073744383,
Ubuntu 51073744504 and Sanitizers 51073744423 successful; Windows
51073744337 and Coverage 51073744431 still running. Require the
complete functional gate before publication. No Format run returned.

Route gradient and set_gradient through the checked first-degree
index accessor, which requires a valid variable and degree >= 1.
Reject missing gradient storage rather than fabricate an out-of-range
reference. Both calculus operations validate the variable before
any degree-zero shortcut; differentiation of a degree-zero jet
returns a zero jet of the same coefficient characteristics.
Antidifferentiation rejects maximum DegreeType before incrementing.
Allocate all calculus results from the input coefficient prototype.
Use the known dense storage count to enumerate coefficients, and
avoid incrementing a MultiIndex beyond the last processed element.
The integration constant is zero, including all terms independent
of the integration variable. Preserve existing normalized Taylor
coefficient semantics, without a second differentiation algorithm.

Add 110 lines of exact independent Rational, DP and MP128 regression
oracles for both partial derivatives, integration in one variable,
zero integration constant, derivative of the integral, degree-zero
calculus, invalid first-order access and variable indices, zero
argument rejection for calculus, maximum-degree overflow and
unchanged inputs. Inverse edits checked; no old tests removed.
No native build, performance claim, apply-format, Gitlink or workflow
change. Evaluation, zero-argument arithmetic, vector factories,
mixed-precision mutation and residual normed contracts remain open.
Geometry and F3 remain suspended.


Publication gate: EOP-94 Windows 51073744337 and Coverage
51073744431 completed successfully. All five functional workflows
now passed. Publish the EOP-95 candidate without changing its source
or regression test blobs.


## 2026-12-22 — EOP-96: dense evaluation and zero-argument arithmetic

EOP-95 886f159 passed macOS 51074923156, Windows 51074923206,
Ubuntu 51074923116, Coverage 51074923136 and Sanitizers 51074923137.
No Format run returned for that SHA.

Consolidate the two public evaluation overloads in one implementation
using the existing precomputed-power algorithm and normalized Taylor
coefficients. Construct the power table with the argument coefficient
prototype, validate dimensions before evaluating, and handle degree zero
or zero arguments without stepping an empty multi-index. Enumerate
the known dense coefficient count without incrementing beyond the
last term. Multiplication accumulation now handles zero arguments
directly and bounds both graded loops by their checked coefficient
counts, including the maximum-degree termination case. Add/sub/mul
dimension mismatches use checked preconditions. For degree-zero or
zero-argument Series composition only the constant series coefficient
is required; retain the inner coefficient prototype and requested
degree. Printing uses the same finite storage traversal without
incrementing empty or final indices.

Add 90 lines of Rational, DP and MP128 tests with exact independent
evaluation and arithmetic oracles, both public evaluation overloads,
degree-zero and zero-argument evaluation, binary arithmetic, accumulation,
composition, printing and invalid dimensions. Also instantiate the
heterogeneous Integer-coefficient/Rational-argument evaluation path
with an exact rational oracle. All old tests retained; inverse edits
checked. No native build or benchmark; CI must qualify the changes.
The bounded convolution loops recompute counts, so performance is not
claimed. Aliased product accumulation, vector factories, mixed precision
mutation and the remaining normed contracts remain open. No apply-format,
Gitlink or workflow changes; Geometry and F3 remain suspended.


## 2026-12-22 — EOP-97: dense accumulation aliasing and compound assignment

EOP-96 6fba1e7 passed Ubuntu 51076933626, macOS 51076933893,
Windows 51076933912, Coverage 51076934189 and Sanitizers
51076934033. No Format run returned for that SHA.

Product accumulation into an operand previously read coefficients
after they had been modified by the same convolution. Snapshot
only an aliased source (one copy when both sources are the destination)
and reuse the existing convolution and its rounding order. Snapshot
the scalar operand in scalar accumulation and compound scaling/division
so a reference to a destination coefficient remains the original
factor throughout. Preserve the existing destination-degree truncation
of accumulation; scalar accumulation over an aliased jet itself
remains elementwise once the factor is stable.

Member compound jet addition/subtraction previously compared only
storage sizes through the underlying vector operations, not argument
sizes or degrees. Reuse out-of-place add/sub and adopt the resulting
common degree and coefficient characteristics. The existing free
compound addition delegates to the member implementation, avoiding a
second contract. Explicit assign retains its historical prefix-copy
semantics (including the higher destination coefficients), but checks
the dimensions and degrees with release-active preconditions.

Add 110 lines of Rational, DP and MP128 tests with independent exact
polynomial oracles for left/right/both product aliasing, mixed-degree
accumulation, scalar-factor aliasing, scaling/division, member and
free compound addition, subtraction, self-aliasing, prefix assignment,
equal-size but incompatible dimensions, invalid degree and zero-argument
aliasing. Check preservation of the original operands and old tests.
Inverse edits and complete tree scope checked. No native build or
benchmark; the extra copies occur on aliased convolution or scalar
factor paths, and compound jet addition/subtraction materializes a
result. No performance claim. Vector factories, mixed-precision
coefficient mutation and remaining normed contracts remain open.
No apply-format, Gitlink or workflow changes; Geometry and F3 remain
suspended.


### EOP-97 follow-up: retain actual self-aliasing without Clang self-assignment warning

Observed EOP-97 workflow states before correction: Ubuntu 51081149556: in_progress/pending; Sanitizers 51081152892: completed/failure; Coverage 51081152770: completed/success; macOS 51081149671: completed/success; Windows 51081149661: completed/success.
The maintainer supplied the Clang 16 Sanitizers diagnostic at
test_differential.cpp:2409: -Wself-assign-overloaded promoted to
an error by -Werror for the intentional r -= r regression.

Bind a const D& self to r, then exercise r += self and r -= self.
The right operand is the very same object, not a copy; the
independent coefficient oracles and both self-aliasing operations
remain unchanged. This avoids the syntactic self-assignment warning
without disabling diagnostics, modifying production code or weakening
the regression. Exact inverse edit verified. No native build,
apply-format, Gitlink or workflow changes. Require the corrected
commit's functional CI before EOP-98. Geometry and F3 remain suspended.


## 2026-12-22 — EOP-98: dense vector factories and construction characteristics

EOP-97 follow-up d280366 passed macOS 51083856056, Sanitizers
51083856062, Windows 51083855936, Ubuntu 51083856212 and Coverage
51083856245. No Format run returned for that SHA.

Dense vector factories previously allocated components through X(0)
and wrote first derivatives even at degree zero. Moreover the generic
Vector/UniformArray had no dense jet construction characteristics,
so its reconstructed zero could lose the jet dimension, degree and
coefficient precision. Provide dense construction characteristics
containing these three parameters, using the underlying coefficient
vector's existing characteristics and Utility construction helpers.
Reuse the scalar constant/variable factories for vector components,
with the coefficient vector's zero as prototype, even for empty
outputs. Use release-active dimension preconditions. Preserve the
generic Vector representation; do not introduce a new specialization
or duplicate the scalar initialization algorithm.

Add 82 lines of Rational, DP and MP128 regression tests for constants,
identity gradients, vanishing higher terms, degree zero, zero argument
constants, empty vectors and reconstruction of zero elements with the
original characteristics, invalid sizes and input preservation.
Prior tests retained; inverse edits and recursive tree scope checked.
The generic vector's historical mutable component references still
permit changes to component metadata through inherited mutation paths;
this increment does not establish a general restricted-reference
contract. Mixed-precision mutation and residual normed contracts remain
open. No native build, benchmark, apply-format, Gitlink or workflow
changes. Geometry and F3 remain suspended.


## 2026-12-22 — EOP-99: dense mixed-precision storage contracts

EOP-98 7351b38 passed macOS 51086033349, Sanitizers 51086033560,
Windows 51086033400, Coverage 51086033470 and Ubuntu 51086033465.
No Format run returned for that SHA.

The pinned Numeric FloatMP copy assignment adopts source precision,
and Bounds arithmetic derives a result at the common lower precision.
Writing such results directly into a dense coefficient vector can
invalidate its recorded construction characteristics. Reconstruct
zero_coefficient from the coefficient storage metadata rather than
the potentially mutable constant. Use one storage conversion helper
for explicit value/gradient setters, scalar assignment and constant
addition/subtraction, prefix assign, both accumulators and the Series
Horner coefficient writes. Fixed-destination paths retain the
destination characteristics: use the existing characteristic-aware
numeric conversion if available (Bounds conversion rounds outward),
otherwise require compatible comparable characteristics. No new
rounding algorithm. In contrast whole-jet scalar multiplication and
division reuse out-of-place coefficient vector operations and adopt
the resulting common characteristics; scalar division uses the
actual division rather than a double reciprocal. A higher destination
precision does not restore accuracy lost in lower-precision operands.

Add 79 lines of MP64/MP128 independent exact coefficient regressions
covering mixed-precision binary and compound operations, setters,
prefix assignment, accumulation, Series composition, unchanged inputs
and outward enclosure preservation for a non-dyadic rational. All
prior tests retained; exact inverse edits and tree scope checked.
The legacy mutable raw coefficient references, public storage fields,
raw pointer constructor and generic Vector<DenseDifferential<X>>
component references are not redesigned or fully protected by this
increment. This is a fixed-destination/whole-result contract for the
explicit methods, not a general invariant guarantee under arbitrary
external mutation. No native build or benchmark; CI must qualify it.
No apply-format, Gitlink or workflow changes. Remaining dense mutation
audit and normed composition audit open. Geometry and F3 suspended.


## 2026-12-22 — EOP-100: dense pointer construction

At candidate preparation EOP-99 e3acb94 had macOS 51089137842,
Ubuntu 51089137639, Sanitizers 51089137611 and Windows 51089137470
successful; Coverage 51089137411 still running (macOS succeeded,
Linux at dependency setup). Require all five before publication.

The legacy pointer constructor allocated default coefficient storage
and then assigned each source coefficient directly. For parametric
coefficients this can require an unavailable default characteristic or
leave the coefficient precision inconsistent with the storage metadata.
Infer characteristics from the first source coefficient where the
destination type is constructible from it; otherwise retain the
historical default-characteristics construction. Add an overload
accepting an explicit destination coefficient prototype, including
for exact integer input to parametric validated coefficients. Both
paths share one copy loop, using the existing EOP-99 storage conversion
helper and Vector::set. Null pointers are rejected before dereferencing;
checked coefficient and byte counts remain in the allocation path.
The caller still supplies a valid readable array of the required
length; a raw pointer cannot communicate its extent.

Add 53 lines of regressions for MP64/MP128 inference and explicit
prototypes, mixed precision outward conversion of one third, exact
integer input to Bounds and Rational, zero-argument constants, null
pointers, overflowing dimensions and unchanged inputs. Inverse edits
and complete tree scope checked. No native build or benchmark.
The explicit prototype overload is additive; existing pointer API
retained. Do not privatize public fields or change reference return
types without a compatibility decision. Arbitrary external mutation
through these legacy interfaces and generic dense vector component
references remains outside the guaranteed invariant. Normed audit
still open. No apply-format, Gitlink or workflow changes; Geometry
and F3 suspended.


Publication decision: the maintainer explicitly requested publication despite the pending EOP-99 Ubuntu Coverage job 51089137411 (dependency setup). Four other functional workflows and macOS Coverage succeeded. This overrides only the sequencing requirement, not the qualification requirement. EOP-100 is published, not yet CI-qualified. Preserve candidate source and regression blobs.


## 2026-12-22 — EOP-101: shared certified Taylor remainder majorant

EOP-100 cb54f77 passed Ubuntu 51096397279, macOS 51096397302,
Coverage 51096397502, Sanitizers 51096397280 and Windows 51096397209.
This qualifies the cumulative EOP-99/EOP-100 code; EOP-99's own
Ubuntu Coverage job 51089137411 remains pending at dependency setup.
No Format run returned for EOP-100. The maintainer elected to retain
the existing pointer construction API; no further redesign of that
legacy interface is required for this campaign.

Use a single certified_taylor_majorant helper for the legacy analytic
kernel, Tan, Tanh and the elementary composition kernel. Multiply
the derivative bound by each displacement factor with upward rounding,
instead of computing the isolated power (which may overflow even for
a representable complete product). Reject nonfinite or negative
factors and nonfinite intermediate results. Preserve the existing
caller-specific cutoff: magnitude of the scalar image for Tan, width
for Tanh and other elementary functions, no cutoff for legacy.
The cutoff is a usefulness criterion, not a certificate. An early
cutoff is valid only when rho >= 1; smaller rho can shrink the bound.
Legacy exceptions and elementary certified scalar-image fallbacks
are retained.

Add 42 lines of independent DP/MP128 regression oracles for the
shared helper: zero and nonzero coefficients with an isolated power
2^1200 and finite complete products 0 and 2^200, strict cutoff,
shrinking displacement, zero order and zero displacement, negative
and infinite factors, and actual DP overflow. Preserve the existing
public composition regressions unchanged. Rebase the two prepared
blobs onto the actual EOP-100 tree, with this journal entry.
No native build, benchmark, apply-format, Gitlink or workflow changes.
EOP-102 (shared fixed-order Horner/fallback kernel) is a separate
prepared source increment and is not included here. CI qualification
remains necessary, but an infrastructure-only pending job need not
prevent publication on maintainer instruction. Geometry and F3
remain suspended.


### EOP-101 follow-up: guard optional engagement before numeric comparisons

The maintainer reported GCC 13 aborting test_algebra in certified
generic analytic composition at displaced centres, after check 5.6,
with std::optional<FloatDP>::_M_get asserting engagement. The
new majorant combined an optional cutoff engagement test with
Ariadne numeric comparisons in a single && expression. The pinned
Numeric FloatDP comparison operators return Ariadne::Boolean;
overloaded logical conjunction does not provide built-in short
circuit evaluation. Thus dereferencing an absent cutoff is unsafe.

Use an explicit outer has_value() guard at both cutoff checks,
with value() only inside that branch. Retain the same mathematical
conditions and outward arithmetic, including the no-cutoff legacy
path. Add five lines of focused regression coverage for explicitly
disengaged cutoff, order zero and positive order, independently
expected products 2 and 8, for DP and MP128. Existing regressions
unchanged. No diagnostics suppressed, no dependency/workflow changes.
macOS 51097736615 and Sanitizers 51097736715 were green on EOP-101
at the initial check; remaining workflow conclusions not yet complete.
The reported crash is a production-code defect, not an incorrect
test oracle. Publish the repair separately before EOP-102; rebase
that prepared candidate onto the corrected majorant, not the old
blob. No local build or apply-format. Qualification remains pending.


## 2026-12-22 — EOP-102: shared normed Taylor composition and scalar fallback

EOP-101 follow-up fc6ed9b CI at preparation: Windows 51099772223: in_progress/pending; macOS 51099772184: completed/success; Ubuntu 51099772346: completed/success; Sanitizers 51099772123: completed/success; Coverage 51099772308: completed/success.
Publication and qualification remain distinct, per maintainer instruction.

Rebase the previously prepared EOP-102 source increment onto the
actual corrected EOP-101 follow-up, using an exact replacement of
the Tan/Tanh/elementary region only. Verify the optional engagement
guards from the follow-up are preserved and that the inverse edit
recovers the corrected parent. Share the complete fixed-order
Taylor/Horner and scalar-image fallback algorithm across Tan, Tanh
and the elementary operations, not just the remainder calculation.
Keep the caller-specific domain checks, singleton and saturation
shortcuts, closed inverse-circular endpoints and cutoff criteria.
Check each lazy series coefficient before requesting the next.
Reduce production source by 1560 bytes relative to the corrected
parent (normalized line endings).

Add 40 lines of direct DP/MP128 kernel regressions: exact quadratic
pointwise oracle with positive cutoff, zero-cutoff scalar fallback
at every selected point, positive but unattainable cutoff for
Tanh and preservation of the input probe. Retain the previous
public dispatch regressions and explicit absent-cutoff tests.
No native build, benchmark, apply-format, Gitlink or workflow changes.
Qualify the new commit through CI; remaining audit and maintainer
format checkpoint precede closure of Algebra. Geometry and F3
remain suspended.


## 2026-12-22 — EOP-103: common certified Horner and lazy coefficient validation

EOP-102 e93e93b passed Windows 51100837508, Sanitizers 51100837734,
Ubuntu 51100837256, macOS 51100837180 and Coverage 51100837113.
No Format run returned for that SHA.

Audit the remaining overlap between legacy analytic composition and
the common elementary normed kernel. Both use the same normalized
Taylor coefficient semantics, outward majorant, centred displacement
and Horner polynomial. Share finite/ordered coefficient validation,
sequential lazy series validation, and the retained-polynomial
Horner evaluator, parameterized only by omitted order and whether
sweeping is enabled. Preserve the existing legacy orders 18, 21,
20, the elementary order 20, and the existing sweep call counts,
threshold and multiplication order. Keep the existing distinct
domain, exception and scalar fallback policies. In the legacy
range series validate each coefficient before requesting successors
rather than generating the final order through potentially nonfinite
intermediate coefficients. Preserve the optional engagement repair.

Add 28 lines of DP/MP128 regressions for a finite polynomial series,
a nonfinite reciprocal series on a zero-crossing range, finite
and infinite interval validation, exact quadratic evaluation at
displacement one, and swept/unswept execution and threshold. All
existing tests, including legacy sweep counts and public dispatch
oracles, remain intact. No new public API or duplicated numerical
algorithm. The distinct normalized geometric and exponential tail
algorithms remain distinct because their analytic bounds and scaling
are method-specific; do not force them through the fixed-order
Taylor certificate. No native build, benchmark, apply-format,
Gitlink or workflow changes. CI qualification and final audit of
remaining normed contracts precede the maintainer format checkpoint.
Geometry and F3 remain suspended.


## 2026-12-22 — EOP-104: normalized series tolerance and geometric tail contract

EOP-103 56a2e56 passed Ubuntu 51102524376, macOS 51102524465,
Coverage 51102524317, Sanitizers 51102524348 and Windows 51102524215.
No Format run returned for that SHA. Continue from the actual tip,
not the stale EOP-91 plan snapshot.

The geometric degree selector returned the radius fallback before
validating the hint; an invalid hint could be silently ignored if
the normalized radius rounded up to one. Explicitly reject negative
or nonfinite normalized radii and validate the hint before the
radius fallback. Share the finite/nonnegative hint validation and
zero-hint default (2^-52) with the scaled exponential. Keep the
singleton and closed sqrt endpoint shortcuts, which require no
series hint; do not change the geometric bound, search budget,
Horner evaluation, exponential scaling or fallback enclosures.

Add independent DP/MP128 exact dyadic tail tests (rho=1/2 gives
2^(1-d), with or without division by d), minimal admissible degrees,
zero-radius and zero-hint cases, radius-one fallback, invalid
radii and invalid hints, including public Rec/Log/Sqrt/Exp
non-singleton dispatch. Preserve all prior tests. Exact inverse
edits and full tree scope checked. No native build or benchmark;
qualification through CI required. No apply-format, Gitlink or
workflow changes. Legacy public raw dense mutation interfaces
remain as previously decided. Geometry propagation and F3 remain
suspended; finish the residual audit before the maintainer format
checkpoint.


## 2026-12-22 — EOP-105: dense scalar encapsulation (stage 1)

EOP-104 61a4c9e passed macOS 51129254240, Ubuntu 51129254191,
Coverage 51129254183, Sanitizers 51129254020 and Windows 51129254096.
No Format run returned for that SHA.

The maintainer explicitly authorizes removing uncontrolled dense
mutation paths after auditing users and planning adaptation. This
supersedes the previous compatibility deferral for public storage,
mutable scalar coefficient references and mutable dense vector
component references. Retain the pointer construction API as decided
at EOP-100; its readable extent is a caller precondition, not a mutable
storage export. Organization-wide code searches for DenseDifferential,
dense_differential.hpp, DenseDifferentialCharacteristics, scalar_constant
and scalar_variable found only the dense header, test_differential.cpp
and this journal. This is indexed default-branch evidence, not proof
of absence of private, unindexed or external users. No downstream
source adaptation has been identified by this search.

Stage 1: make dimension, degree and coefficient storage private.
Remove mutable value, data and subscript access. Returning const
Vector<X>& is insufficient: pinned Utility 245c5fa UniformArray::set
is const and unchecked for index, and Vector::array exposes it.
Expose std::span<const X> as a read-only graded coefficient view,
and coefficient_characteristics() separately. Add checked
set_coefficient_at and set_coefficient, routing set_value and
set_gradient through the same existing characteristic-preserving
conversion. All dense free algorithms and scalar initialization/
assignment paths use controlled writes; pointer initialization
retains its checked construction helper. Cross-coefficient conversion
can access private storage through friendship of dense specializations.
No new numerical or rank algorithm. Views borrow storage and are
invalidated by replacement/destruction.

Adapt all existing dense test writes without changing their independent
oracles: multi-index writes use set_coefficient, graded position writes
set_coefficient_at, first derivatives set_gradient and read metadata
coefficient_characteristics. Preserve aliasing tests (value still
returns a const reference). Add compile-time assertions of private
fields and const read types and runtime MP64/MP128 outward inclusion,
precision, bounds and invalid-dimension tests. Native build and CI
qualification pending.

Stage 2 (separate commit after functional gate): protect the homogeneous
Vector<DenseDifferential<X>> boundary. The primary Vector currently
returns mutable CheckedAssignable references (inheriting the scalar
API), uses unchecked/release-assert-only writes in set and expression
construction, and exposes const UniformArray with a mutating set.
Inspect all constructors, range/view access, assignment, resize and
compound operations; prefer a narrow opt-in checked component access
policy reusing the generic Vector implementation rather than a duplicate
vector algebra or unsafe derived-reference proxy. Validate construction
and per-component replacement against common dimension, degree and
coefficient characteristics; full-vector arithmetic may adopt the
result characteristics. Preserve whole-jet scalar arithmetic and
read access. Audit generic paths and add mixed degree/precision,
aliasing, empty, rejection and negative compile-time access tests.
Do not claim the vector invariant is closed until stage 2 is qualified.
Separate remaining sparse/univariate calculus boundary audit from
this dense representation migration. No apply-format, Gitlink or
workflow change; Geometry propagation and F3 remain suspended.


## 2026-12-22 — EOP-106: controlled homogeneous dense vectors (stage 2)

EOP-105 6d19851 passed Ubuntu 51137014132, macOS 51137014203,
Sanitizers 51137014174, Coverage 51137014310 and Windows 51137014172.
No Format run returned for that SHA. The stage-1 scalar read-only
coefficient interface is qualified by these workflows.

Continue the authorized migration with a single opt-in policy on the
existing primary Vector, enabled only for DenseDifferential. Use const
component references for subscript, at and get; export a span<const D>
instead of UniformArray; make ranges read-only even when constructed
via mutable project or directly. Bounds and characteristic checks are
release-active. Imports from ordinary arrays, lists and UniformArray
are copied and validated before the constructor completes; generated
components are checked before storing, evaluate each index only once,
and use fully constructed temporary storage for exception safety.
Expression construction uses the same checked component replacement.
An explicit prototype permits empty vectors with preserved metadata.
The policy rejects moved-from empty dense scalar storage as a component;
moved-from scalar usability itself is not redesigned.

Reuse existing Vector arithmetic via ProvideVectorOperations for the
opted-in type. Whole-vector compound operators replace a completed
out-of-place result rather than altering components independently.
Add dense jet compound multiply/divide by delegating to the existing
scalar mul/div, needed by the generic compound type deduction. Constrain
the existing scalar wrappers to scalar operands, so they do not
accidentally match vectors. Concatenation uses checked writes and matching
common characteristics, including empty inputs. Ordinary Vector access,
arithmetic and generator behavior remain on the existing branches; no
duplicate dense vector specialization or numerical kernel.

Add MP64/MP128 independent polynomial coefficient tests: const-access
types, read-only range/projection, heterogeneous import and generator
rejection, once-only generation, empty prototype, checked replacement,
mixed-degree/precision compound arithmetic and aliased jet scaling,
range self-assignment, resize, concatenation and unchanged operands.
Stage-1 and other tests preserved. Static inverse edits and recursive
tree scope checked; no native build or benchmark, CI qualification
required. Extra prototype copies in checked generation, whole-vector
materialization and multi-argument join are not benchmarked. Generic
Vector clients not opted in retain their existing legacy access; this
does not close the sparse Differential specialization or other
containers such as Matrix. No apply-format, Gitlink or workflow changes.
Continue only after functional CI; then residual scalar calculus
boundary and final audit. Geometry and F3 remain suspended.


## 2026-12-22 — EOP-107: differential calculus degree and index boundaries

The maintainer explicitly instructs us not to wait for intermediate CI
completion when continuing development. Independent commits may be
published while earlier CI is pending; prioritize observed failures
and require complete functional qualification before downstream
propagation. This supersedes intermediate-CI waiting instructions in
earlier entries, not the final Algebra gate.

EOP-106 e3bf1cb workflow snapshot at publication:
- Ubuntu 51141781973: in_progress
- Coverage 51141782010: completed, success
- macOS 51141781748: completed, success
- Sanitizers 51141782028: completed, success
- Windows 51141781759: completed, success.
No observed functional failure in this snapshot.

Sparse scalar and vector derivative/antiderivative validate the
coordinate before evaluating (including constant, empty-vector and
zero-argument cases). Reject antiderivative degree overflow before
constructing the result, as already done for DenseDifferential.
Remove unused multi-indices. In the univariate differential, guard
both antiderivative overloads against degree overflow. Use SizeType
for inclusive coefficient loops that could wrap at the largest
DegreeType (uint16_t); preserve arithmetic and truncation formulas.
No change to the finite Series index type or lazy-series algorithms.

Add independent sparse DP/MP128 calculus oracles, invalid coordinates,
empty vectors and degree-overflow cases, including nonzero sparse
integration to maximum degree without dense allocation. Univariate DP
approximation tests exercise integration to degree 65535, both
integration constants, derivative recovery, unary negation, addition,
subtraction and scalar multiplication at that boundary, and overflow
rejection. Previous tests preserved. Static source and test inspection
only; native build, performance and functional CI remain unqualified.
No apply-format, Gitlink or workflow changes. Continue the independent
flow/calculus and residual mutation audits without waiting for CI;
Geometry propagation and F3 remain suspended until their respective
gates.

## 2026-12-22 — EOP-108: differential flow coordinates and degree bounds

The four value-based flow entry points reject overflow when raising the
field degree by one. The jet-based entry point computes the cap in
SizeType before narrowing. Explicit vector characteristics preserve
empty state spaces. Composition retains its established positive
outer-degree precondition. Autonomous parameters start after the independent time
coordinate, matching the documented `(x0, t, a)` layout.

DP and MP128 tests compare coefficients against the closed-form flows
for autonomous parameterized and time-dependent parameterized
fields. They also cover maximum-degree rejection, jet degree capping,
and empty-state dimensions and precision. No dependency pins changed.

### 2026-12-22 — preserve generic positive-radius compatibility

Function's downstream explicit instantiations of NormedAlgebraOperations for
TaylorModel exposed a template deduction regression after the Geometry/Algebra
upgrade. cast_exact(average()) is a raw Float, whereas cast_exact(radius())
is Positive<Float>. The newly introduced normed_geometric_range helper deduced
F from both arguments, unlike the pre-refactoring implementation. The local
PointwiseNormedProbe previously returned raw F for both and missed this case.
Deduce F solely from the average using std::type_identity_t<F> for the radius;
the lossless base conversion preserves the radius and directed endpoints.
Keep the original probe scenarios, including invalid negative raw radii, and
add DP/MP positive-upper-bound radius probes for reciprocal, logarithm,
exponential and square root (including the touching-zero range fallback).
No change to the recurrence, interval formulas, domain checks or Function
contract. No local compilation or apply-format; CI qualification pending.

## 2026-12-25 — F3 prerequisite: native directed-interval Chebyshev coefficients

Function's certified division a6ee680 and native Bounds calculus 5aba4d6
are qualified by all five functional workflows. To extend the native
Chebyshev model to the validated Interval coefficient backend, provide the
univariate and tensor Chebyshev instantiations with FloatDPUpperInterval
and FloatMPUpperInterval. The univariate expansion and monomial
instantiations are prerequisites of the existing tensor composition and
basis conversion kernels. Do not duplicate those kernels or replace the
stored Interval coefficients with Bounds coefficients. Individual directed
interval operations retain their existing Interval-layer implementation.

The normalized full-box enclosure uses the same constant-mode plus
outward coefficient-magnitude sum as the Bounds implementation. Construct
the two directed endpoints at the actual native precision. The range
return type is the coefficient enclosure type. Existing approximate and
Bounds algorithms and instantiations are retained.

Reuse the native arithmetic, range, calculus, composition and certified
sweep tests for both Interval precisions. Extend the public-header
linkage test to cover the new scalar symbols and basis conversion.
This is the Algebra prerequisite only; it does not yet enable the
Function model or qualify Raw coefficient storage. Raw needs certified
roundoff accounting, not an unchecked floating-point instantiation.
No dependency pins, workflows, default strategies or apply-format
changes. Local build not executed; downstream propagation requires
the complete functional Algebra gate.

## 2026-12-25 — F3 prerequisite: common tensor product with raw coefficient certificate

Function native Interval 3b7276f is published. At entry Ubuntu and macOS
passed; the remaining workflows were still in progress. Do not rely on
a raw Chebyshev polynomial with unchecked rounded arithmetic. In
particular, global addition of local roundoff is insufficient for a
coefficient used in a later multiplication or recurrence.

Extract the existing tensor product recurrence, ordering and checked
total-degree logic into one coefficient-policy kernel. The Bounds,
Interval and Approximation paths use their original multiplication,
halving, accumulation and zero test. A raw input pair is read directly
from its native sparse expansions; the shared kernel uses the existing
numeric Ball<F,F> scalar arithmetic for local intermediate centres and
radii, at identical native precision, not a converted polynomial.
Ambient rounding is upward for the ball radius's half-width; halving
a contribution uses multiplication by an exact half with its own
roundoff certificate. A nonzero radius is not discarded when its
centre is zero. At the output, store raw centres, sum coefficient radii
outward once, using |T_alpha| <= 1 on the normalized box. The scalar
ball arithmetic is reused rather than introducing a duplicate raw
roundoff algorithm. Input model remainders and final sweeping are
not part of this polynomial-product certificate.

Tests cover exact tensor branch products, cancellation, a nonrepresentable
product against an independent exact dyadic endpoint oracle, native MP
precision, incompatible dimensions/precision, rounding-mode restoration,
and subnormal branch halving for DP. Existing native arithmetic tests
remain. This is a prerequisite, not a complete Raw model: extend the
same coefficient-policy pattern to addition, scalar multiplication,
composition and calculus, and qualify before exposing Raw in Function.
Audit the ball arithmetic at the exponent boundaries before claiming
full general Raw certification. No local build, apply-format, change
to default strategy, downstream gitlink or workflow changes.

## 2026-12-27 — F4 performance revisit: tensor product baseline

Function 813d650 profiling on the maintainer's machine identified the
native tensor product as the dominant cost of representative Chebyshev
model multiplication (97.21% ratio of separate medians at dimension 4,
grade 14); sweeping and error propagation were much smaller.
Algebra ef45b99 is the exact dependency and current qualified tip.
Before changing the shared coefficient-policy kernel, add a local
benchmark of its public native multiplication callers: synthetic full
total-degree dyadic tensor, exact sparse normalized Function argument,
both orders and smaller dense-dense cases, Bounds and Interval DP/MP128.
Check metadata and exact independent mode-sign point references outside
timing. Retain the existing production kernel and raw certificate path
unchanged. No dependency or workflow changes; no local measurements
by the assistant. Future optimization must preserve accumulation order
or establish certified equivalence, keep a bounded sparse fallback and
qualify every active backend before propagation through Geometry.

## 2026-12-27 — F4 performance revisit: bounded indexed tensor accumulation

The baseline 9a88474 is functionally green (5/5, Format deferred while
editing Algebra); all 80 local configurations completed. The dimension 4,
grade 8 dense-dense products dominate aggregate time. Replace repeated
ordered-map lookup at each tensor leaf by mixed-radix direct addressing
when the rectangular support fits 131072 slots and a 16 MiB inline
workspace estimate (optional coefficients plus touched indices), and
at most sixteen slots per input pair. Dynamic MP limbs and vector
capacity overhead are excluded from this estimate. Otherwise use the
original sparse map strategy. Checked multiplication of radices avoids
overflow; sparse high-degree and empty supports do not allocate a dense
workspace. Maintain a single pair/branch recurrence, coefficient
policies, exact-zero semantics and degree preconditions. Preserve the
first contribution and subsequent accumulation order for every mode.
Reconstruct touched indices once and retain the ordered result map,
including cancelled coefficients, so raw certificate summation order
also remains unchanged. No change to public polynomial API, coefficient
arithmetic or raw model status.

Add differential indexed-versus-sparse tests for Approximation, Bounds
and Interval DP/MP128, including non-dyadic coefficients, uncertainty,
branch collisions, empty and sparse fallback and workspace cap. Extend
the existing raw certificate tests with forced sparse comparisons,
including subnormal cases; preserve independent dyadic soundness
oracles and rounding restoration checks. No change to benchmark
workloads, dependencies or CI workflows. Local OLD/NEW measurements and
functional CI are required; do not propagate until qualified and Format
is applied by the maintainer.

## 2026-12-27 — F4 performance revisit: reuse checked tensor degrees

Algebra 0270ca7 is functionally green on all five workflows. The local
80-case comparison improved every median (median speedup 1.468x,
aggregate ratio 1.805x); Bounds DP dense-sparse dimension 4 degree 14
improved from 9826.792 to 3010.791 us. Preserve the existing indexed
and sparse accumulator selection and the benchmark source.

Hoist the left index view out of the inner pair loop. Cache the checked
total degree of each left term for its row and the right term degrees
by ordinal across rows, only when first used by a nonzero contribution.
Keep the pair-specific sum overflow check. Skip allocation of the right
cache for a single left term or more than 131072 right terms; the left
degree is still reused. This adds bounded linear metadata storage and
avoids repeated degree scans without changing coefficient arithmetic,
branch order, accumulation order, zero semantics or output ordering.
The ordinal advances even when a contribution is skipped. Do not
prevalidate skipped products or use unchecked cached index degrees.

Extend the existing six-backend differential suite with explicit
stored zero modes, cached degree zero, maximum-degree products,
overflow rejection in both operand orders and a small independent
analytic product. Existing raw roundoff, subnormal and rounding-mode
tests remain. No change to benchmark workload, production policy
thresholds, dependencies, workflows or Raw storage status. Run the
same local benchmark against 0270ca7 and 9a88474; gate further work on
actual performance and functional CI. Format stays deferred within
Algebra and must be applied by the maintainer before propagation.

## Native Interval Bernstein coefficients (F5a prerequisite, 2026-12-29)

Instantiate the existing scalar and tensor Bernstein kernels for FloatDPUpperInterval and FloatMPUpperInterval. Share the endpoint checks for subdivision, division, affine restriction and the coefficient hull with Bounds; keep directed interval arithmetic and the original coefficient family. The promoted de Casteljau path also uses the selected interval precision. Existing analytic tests are reused for interval hulls, evaluation, uncertain subdivision, arithmetic, products, outward basis conversions, calculus and composition. Additional simplification and precision qualification remains part of F5a. No changes to the existing Bounds or Approximation algorithms or default policies. Function's normalized chart adapter and uniform remainder model are subsequent increments.

### Interval simplification and working precision qualification (2026-12-29)

Reuse the existing scalar/tensor degree-reduction and sweeping certificate tests for native UpperInterval DP/MP, including uncertain and non-dyadic coefficients and scalar/tensor arity parity. Test helpers embed the uniform residual at its own precision and read the appropriate outward endpoint without changing the model coefficient type. Exercise MP64/MP128 mixing in arithmetic, products, raw and interval evaluation, empty-dimensional evaluation, subdivision and composition, verifying minimum working precision. Only tests and the design journal change; this completes the planned Algebra coverage increment before propagation through Geometry to Function, subject to functional qualification.
