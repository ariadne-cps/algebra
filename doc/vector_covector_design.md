# Vector and covector transpose ownership

## 2026-12-22 — remove layout-dependent reinterpretation

Nonlinear Programming [416d141](https://github.com/ariadne-cps/nonlinear-programming/commit/416d141120cfb48231e29c5d865ccbec9ea7787e)
passes Ubuntu, macOS, Sanitizers, Coverage and Format, but Windows fails
with widespread std::bad_alloc in minimisation and feasibility routines.
The failing solvers use vector/covector transposition, including
transpose(ddfx.gradient()). Algebra's Vector gained a private
VectorAccessPolicy base; Covector did not. The existing reinterpret_cast
between these unrelated classes is undefined behaviour and depends on
identical storage offsets, which multiple empty bases need not have under
MSVC. This is a concrete source defect and a strong explanation of the
platform-specific regression; the Windows stack trace is not available,
so causal confirmation requires downstream regression.

Replace both transposes with owning values, preserving element
characteristics and all components. Use the existing checked vector
assignment and UniformArray storage, not a second representation.
Covector::zero_element uses stored characteristics, including for an
empty covector. Update Python function pointer signatures to match
the value-returning API (also avoids returning references to by-value
binding arguments). No change to numerical formulas or solver tests.
Add DP/MP approximate and bounds regressions for both directions,
temporary operands, ownership independence, and empty precision.
No local compilation or apply-format. Qualify Algebra and the
downstream Nonlinear Programming Windows regression before propagation
to Constraint Solving and Set. Other legacy layout-dependent casts,
including SymmetricMatrix::to_vector, are not changed by this increment.

## 2026-12-22 — align legacy empty-covector regression with the new contract

The transpose fix [497e7fe](https://github.com/ariadne-cps/algebra/commit/497e7fee762666ae740005ea80942e2402f2dbbd)
left an obsolete Debug-only exception expectation in test_matrix.cpp:444.
The user reported the failure and approved replacing that expectation
with checks of the actual zero value and stored precision. Apply the
correction on top of the user's formatting commit [8f757e1](https://github.com/ariadne-cps/algebra/commit/8f757e109ba1e8cd87e64f48160952438bdbb363).
Check both FloatDPApproximation and FloatDP empty covectors in Debug and
Release, retaining the existing empty-stream checks and all other tests.
No production code, numerical algorithms, dependency pins or formatting
configuration changed. CI qualification remains pending; no downstream
propagation until the user authorizes it.
