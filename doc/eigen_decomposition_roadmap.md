# Spectral implementation roadmap

Baseline: `250ecf0` (merged into main; six workflows passed).

The [design reference](eigen_decomposition_design.md) describes the mathematical
contracts. This roadmap records development status and outstanding verification.

| Phase | Status | Acceptance criteria |
| --- | --- | --- |
| 1. Validated complex eigenpairs | Implementation submitted; verification pending | DP/MP realified Krawczyk certificates, original-family validation, distinct roots, inverse enclosures; 2x2 interval family and dense 3x3/4x4; C++/Python tests and tutorials |
| 2. Dense validated spectra | Planned | Reuse simple eigenpair certificates; independent rigorous root counts for clusters and defective matrices; complete multiplicity |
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
- Compilation, formatting, regression, benchmark and coverage outcomes
  are pending. Do not mark the phase complete until these are verified.
- General multiple-root certificates and dense standalone Spectrum
  validation remain outside this phase.

Keep the roadmap current at each functional milestone. Update the design
reference when functionality or mathematical contracts change, not for
test-only changes.
