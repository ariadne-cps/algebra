# Spectral implementation roadmap

Baseline: `250ecf0` (merged into main; six workflows passed).

The [design reference](eigen_decomposition_design.md) describes the mathematical
contracts. This roadmap records development status and outstanding verification.

| Phase | Status | Acceptance criteria |
| --- | --- | --- |
| 1. Validated complex eigenpairs | Functional tests passed; Format and performance measurements pending | DP/MP realified Krawczyk certificates, original-family validation, distinct roots, inverse enclosures; 2x2 interval family and dense 3x3/4x4; C++/Python tests and tutorials |
| 2. Dense validated spectra | Separated-root implementation submitted; verification pending | Independent rigorous root counts for simple roots, clusters and defective matrices; complete multiplicity |
| 3. Multiple eigenvalues | Planned | Semisimple repeated roots, defective cases, unresolved clusters; distinguish algebraic and geometric multiplicity |
| 4. Certified spectral subspaces | Planned | Rigorous cluster dimensions, invariant bases and restrictions; no requirement of diagonalizability |
| 5. Numerical robustness | Ongoing across phases | Conditioning, precision, overflow, candidate reuse and benchmark regressions |
| 6. Public parity and finalization | Ongoing across phases | C++/Python parity, documentation, tests, coverage and CI |

## Phase 1 verification record

- Implemented realification of the normalized complex eigenpair equations
  using the existing interval root contractor, with pairwise disjoint
  root rectangles and verified interval inversion of the basis.
- Preserved public signatures and existing real-success fast paths.
- Added a diagnostic strategy and extended benchmarks, regression tests
  and both tutorials. Existing typed Python bindings expose the results.
- At commit `ee5d55e`, macOS, Ubuntu, Windows, Sanitizers and Coverage
  workflows passed. C++ and Python Debug tests and Release tutorials passed;
  benchmark targets built, but benchmark timings were not measured.
- Format failed. Numerical coverage reports are not available as workflow
  artifacts. Record them when supplied; do not infer coverage improvement.
- General multiple-root certificates remain outside this phase.

## Phase 2 verification record

- First implementation: independent polynomial root-count certification
  of dense simple spectra by Rouché's theorem. Reuse Faddeev–LeVerrier
  from the validated determinant and midpoint Schur centers.
- This route avoids an EigenDecomposition/Spectrum header dependency
  cycle and does not impose an eigenbasis requirement.
- Retained original interval-family test matrices, changed prior
  unsupported outcomes to required successful enclosures, and added
  exact-root real/complex and genuinely unresolved family cases in DP/MP.
  Python uses existing public bindings.
- Compilation and tests pending. General multiple-root disk counts and
  candidate generation for unresolved Schur clusters remain to be done.

Keep the roadmap current at each functional milestone. Update the design
reference when functionality or mathematical contracts change, not for
test-only changes.
