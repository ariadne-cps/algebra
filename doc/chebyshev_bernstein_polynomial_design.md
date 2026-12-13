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
