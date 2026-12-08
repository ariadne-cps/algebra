# Graded sweeping policy design

## Scope and invariants

The directional-slabs experiments distinguish mandatory total-degree
truncation from optional magnitude removal. Algebra owns the
expansion-level selection and certified charge, Function owns
Taylor arithmetic and certified physical Horner composition, and
Integration owns the trajectory controller and acceptance policy.
A sweep budget is per invocation, not the error of the model or the
physical trajectory. Existing model error is not consumed by a sweep
budget; an uncharged certified early product tail is. The degree cap
always takes precedence. No stateful budget, threshold prediction,
or temporal control belongs in the sweeper.

## Stage 1: common graded policy (2026-12-08)

Introduce GradedPolicySweeper<F> with native precision, hard degree cap,
GradedSweepMode (DegreeOnly, Threshold, ErrorBudget) and one immutable
configuration parameter. DegreeOnly requires zero, Threshold uses the
strict magnitude comparison, ErrorBudget uses the existing greedy
ascending-magnitude prefix after mandatory removal. A zero threshold
and a zero budget are not identical policies: a zero budget can remove
zero-weight optional terms if mandatory charge permits it.

Use the existing SweeperBase scan for degree-only and threshold,
and the existing budget_sweep kernel for budget mode. Preserve the
retained order, sum order, upward charge, precision, diagnostic
classification and deterministic ties. No new selection algorithm.
The product entry point sweep_after_early_cutoff charges an uncharged
tail before ordinary sweep in non-budget modes (matching Function's
current order), and includes it in the budget selection otherwise.
Early-tail diagnostics remain the caller's responsibility.

Keep all legacy concrete types, constructors, default policies and
kernels unchanged for now; unrelated relative and degree-dependent
threshold, null, and trivial policies are not migrated. The new class
requires finite native parameters even though some legacy constructors
have weaker preconditions. Existing external subclasses still work.
DP/MP tests compare retained indices, accumulated charges and diagnostic
buckets against all three graded legacy policies for point, bounds,
upper interval and approximate coefficients, including the early
tail, ties, threshold boundary, rounding and zero-policy distinction.
CI pending.

## Subsequent migration

Function currently recognizes the hard degree cap through concrete
dynamic_cast checks in taylor_model.tpl.hpp, distinguishes budget
early-tail sweeping in multiplication, and requires GradedThresholdSweeper
in the physical composition-budget primitive. The analytic function
composition and threshold accessors also make concrete-type queries.
Do not replace any carried or local policy until the corresponding
capability is explicitly supported and legacy numerical semantics
are checked. Geometry lies between Function and Algebra in the
dependency chain; propagate only the necessary gitlinks when authorized.
Integration can then move the validated experiments to a common policy
without modifying their numerical settings. Only after equivalence
is established should we design coordinated local/reach/endpoint
error allocation or retire legacy types.

No dependency updates in this stage. Formatting left to the user.


## Stage 2: resolve diagnostic classification per sweep (2026-12-08)

Integration activity 7 reports exact numerical agreement in the paired
LALO20 campaign, but a large Threshold-carried runtime regression with
profiling enabled (Integration journal 1945c51). In the ordinary validated
SweeperBase scan, discard_reason used a chain of RTTI queries per removed
term. Legacy GradedThreshold matches the first cast; GradedPolicy matches
only after the preceding unsuccessful casts. This is a plausible cause,
not yet a measured causal attribution.

Resolve the same classification rule once per sweep when a diagnostics
collector is present, and keep only the optional degree comparison in
the per-discard path. Preserve the original RTTI precedence, degree-first
classification, Other fallback for unrecognized subclasses, rounding,
charge accumulation and diagnostic record order. No RTTI classification
when the collector is absent. Point, bounds and upper-interval ordinary
scans use the same rule; approximate, relative and error-budget kernels
are untouched. No new virtual interface or mutable state. Existing DP/MP
legacy/unified comparisons cover the diagnostic buckets and early-tail
semantics; extend all validated coefficient comparisons with unprofiled
unified sweeps to check identical retained indices and charge. CI and
format verification pending, followed by necessary gitlink propagation
and a focused profile-on/off paired experiment. No dependency changes.
