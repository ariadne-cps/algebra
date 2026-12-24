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

## Stage 3: shared implementation and explicit capabilities (2026-12-09)

Integration activity 7 was closed in e3e4976 after the diagnostic-fix
campaign. The user reports that the subsequent validation step had
already been performed and requested proceeding to the next activity.
The previous validation archive is not available in this session;
do not infer new numerical results from this report.

Activity 9: consolidate the common validated ordinary scan for point,
bounds and upper-interval coefficients, retaining directed charge,
order, diagnostic precedence and the disabled-collector path.
Share the degree-cap and absolute-threshold selection predicates;
budget selection already shares its certified greedy kernel.
Preserve existing constructors, defaults, dynamic types and stream
labels. Affine is degree-one truncation; graded, graded-threshold and
error-budget remain compatibility/reference types. Threshold-only
does not impose a hard degree cap. DegreeThreshold selects a
threshold by degree, not a hard cap. RelativeThreshold remains
norm-relative, and Trivial (no removal) and Null (zero removal) are
distinct. Do not silently strengthen legacy constructor preconditions.

Expose non-pure hard_degree_cap, absolute_sweep_threshold and
ordinary_sweep_budget queries on SweeperInterface and Sweeper.
Absent capabilities are distinct from engaged zero values. Unknown
external subclasses default to no advertised capability; no new
pure virtual requirements. Function can use these in activity 10
where the numerical contracts agree. Do not change Function's
legacy analytic-series semantics by treating every hard cap or
absolute threshold as an analytic truncation request.

Audit found current Function Taylor multiplication/analytic paths
and affine conversion, and Integration public solver configuration,
still use concrete legacy types. Retain them; retirement requires
the consumer migration and renewed review, not just numerical
equivalence of the graded modes. No Function or dependency change
in this commit. DP/MP regressions cover capability presence and
zero, affine equivalence against an explicit oracle, and distinct
trivial/null behavior; existing graded and diagnostic tests retain
the coefficient-family and budget cases. CI and user formatting
pending. Next verify Algebra, then propagate only necessary pins
and migrate Function queries in activity 10.

### Stage 3 compile correction, 2026-12-09

The supplied macOS Release build diagnostics for 52be7af identify two
independent compilation defects. Adding explicit capability overrides
exposes missing override specifiers on legacy _write implementations
under Clang -Winconsistent-missing-override. Annotate all eight legacy
implementations consistently, including those not yet instantiated by
the failing build. The shared ordinary scan callbacks also incorrectly
take a const reference to ExpansionConstIterator, whose operator-> is
non-const even though it provides read-only term access. Accept the
existing non-const iterator lvalue by reference in all six callbacks;
do not mutate or advance it in the callbacks or change the iterator API.
These are compile corrections only: no change to selection, charging,
rounding, diagnostic order, policy defaults or dependency pins. Build
and test verification pending; do not propagate until verified.

### Stage 3 NullSweeper compile correction, 2026-12-09

The new DP/MP capability tests instantiate the existing NullSweeper and
expose its previously invalid comparison of a raw Ariadne float with a
C++ double literal. Use is_zero(x), confirmed available for both raw
FloatDP and FloatMP in the pinned Numeric revision 1eae77a. This preserves
exact-zero selection without conversion or allocation of a native zero
per term. Retain all semantic tests. No changes to other policies,
diagnostics, defaults or dependencies. Functional CI still required.

### Stage 3 MSVC degree capability correction, 2026-12-09

MSVC /W4 /WX rejects the implicit unsigned-int to unsigned-short
conversion inside std::optional<DegreeType> in AffineSweeper's
hard_degree_cap return. Construct DegreeType{1u} explicitly before
conversion to optional. Apply the same typed degree constants to all
seven engaged expected-capability arguments in the DP/MP test, to
avoid the identical warning when the test translation unit is built.
All values, capability semantics and assertions are unchanged.
Functional CI remains pending; no dependency or formatting changes.

## Stage 4: operational capabilities for downstream numerical control (2026-12-09)

Activity 9 initial implementation at 4f60604 passed all six workflows.
Geometry 95081d8 pins it and passed all six; Function f22115e pins that
Geometry revision. The cross-repository audit of activities 10--18
identified remaining operations which belong to Algebra, rather than
Function or Integration. Reopen this repository to complete the
abstraction, not to circumvent it with downstream type checks.

Expose immutable absolute-threshold and ordinary-budget retuning,
with the same degree cap, precision and concrete policy family; an
unsupported operation or invalid parameter fails explicitly. Do not
turn a relative/degree-dependent threshold into an absolute one, or
silently replace budget/degree-only policies. A separate capability
advertises graded-threshold trials and permits a degree-only fallback
with the original hard cap. Legacy and unified trial types are retained
for the reference campaign. These factories set no accuracy target;
Function checks each trial afresh and Integration chooses the targets.

Expose budgeted early-tail charging with the existing certified kernel:
false means no change to the expansion or error, true means the tail
and sweep are charged exactly once. Preserve the nonbudgeted diagnostic
order in Function. Separate legacy series hints from ordinary hard caps
and thresholds: only Threshold supplies the series tolerance, only
Graded and unified DegreeOnly supply the series order. Affine is not an
analytic series-order request. No changes to existing defaults, charging
kernels, analytic series algorithms, or dependency pins.

DP/MP tests cover immutable retuning, unsupported operations, series
hint distinctions and shared early-tail charging. The Function audit
also identified the need for stateless physical-coordinate composition
certificates (including mapped-output arithmetic) and common parameter
transformation primitives for reconditioning. Those belong in Function,
not Algebra. Existing Geometry linear_image, Minkowski sum, reduction
and support operations provide the geometric enclosure primitives;
no additional Geometry source change is currently identified. Verify
this Algebra revision before propagating it; no claim of functional CI
yet.

## 2026-12-24 — Python DP/MP parity for existing threshold and graded policies

Function F2's explicit sweeper configuration is currently restricted to
DP because Algebra only registers SweeperDP, ThresholdSweeperDP and
GradedSweeperDP. This is a concrete blocker for the required Python
parity, independent of the generic Function domain work. Register
the corresponding MP types through the same precision-parametric
binding function, retaining DP registrations and numeric-literal
constructors. Both precisions accept an explicitly native threshold,
with a precision check, and expose precision and the existing cap and
threshold queries. Register MP template specializations and convenience
factories. No new sweeping algorithms, policy families, kernel changes,
dependency updates or unrelated refactoring. The binding regression
checks policy conversion, copy, capability values and a threshold
with an MP-only dyadic perturbation, and rejects precision mismatch.
Function adoption follows qualification and Geometry gitlink propagation.
Full local build/test and formatting not performed; CI pending.

## 2026-12-24 — Fix Python sweeping-policy class-name registration

The first MP binding revision fails during module initialization:
`template_<ThresholdSweeper>::instantiate<FloatMP>()` resolves the
unspecialized class name `FloatMPThresholdSweeper`, while the concrete
binding exports `ThresholdSweeperMP`. The same mismatch applies to the
MP graded policy. Add the three MP `PythonClassName` customizations
alongside the existing DP customizations and use `python_class_name`
for concrete registration as well as template lookup. Preserve both
DP and MP public names. Extend the existing precision-parametric
regression to check template indexing identity and construct the
policies through the indexed classes. No numerical or dependency
changes. Build and runtime qualification remain pending.
