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
