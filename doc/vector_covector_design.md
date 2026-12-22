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
