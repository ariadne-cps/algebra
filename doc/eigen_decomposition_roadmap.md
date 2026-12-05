# Spectral implementation roadmap

Baseline: `250ecf0` (merged into main; six workflows passed).

The [design reference](eigen_decomposition_design.md) describes the mathematical
contracts. This roadmap records development status and outstanding verification.

| Phase | Status | Acceptance criteria |
| --- | --- | --- |
| 1. Validated complex eigenpairs | Functional tests passed; Format and performance measurements pending | DP/MP realified Krawczyk certificates, original-family validation, distinct roots, inverse enclosures; 2x2 interval family and dense 3x3/4x4; C++/Python tests and tutorials |
| 2. Dense validated spectra | Functional CI passed; coverage thresholds pending | Independent rigorous root counts for simple roots, clusters and defective matrices; complete multiplicity |
| 3. Multiple eigenvalues | Functional scope complete; all five workflows passed | Semisimple repeated roots, defective cases, unresolved clusters; distinguish algebraic and geometric multiplicity |
| 4. Certified spectral subspaces | Complete multicluster partition passed functional CI | Rigorous cluster dimensions, invariant bases and restrictions; no requirement of diagonalizability |
| 5. Numerical robustness | Root counts and shift reuse verified; comparative benchmark driver submitted | Conditioning, precision, overflow, candidate reuse and benchmark regressions |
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
- The obsolete assertion in the Schur test was corrected at `56359ed`
  (now `17b2ea4` after rebase): validated Spectrum must enclose 9 and +/-3i,
  but validated Schur must remain inconclusive. macOS, Ubuntu, Windows,
  Sanitizers and Coverage passed on `56359ed` before the rebase.
  The rebased tip has no reported workflow runs yet.
- Second implementation: general k-root dominance, adaptive merging of
  unresolved seeds, and localized trace-centered n-root certification even
  when midpoint Schur does not provide seeds. Repeated enclosure labels
  preserve algebraic multiplicity without asserting coincident roots.
- Added exact semisimple, dense nilpotent defective, repeated nonreal and
  uncertain defective-family tests, plus Python parity checks.
- Cluster compilation and functional tests passed at `254a78e` and
  `80ed62e`; general root isolation remains conservative. Eigenbasis multiplicity and invariant-space certification
  are separate phases.

## Phase 3 verification record

- First implementation: retain the separated-root Schur back-solve and
  add complete-pivot numerical nullspace construction for repeated-root
  candidates. Require numerical nullity equal to candidate multiplicity,
  original-input residual and inverse-basis checks. Numerical grouping
  is not an exact multiplicity certificate.
- Test independent repeated rotation blocks and defective coupled
  rotations in DP/MP C++ and Python. Preserve validated repeated-root
  rejection in the original simple-root method.
- Phase 2 cluster commit `2d59f3b` had a signed iterator conversion
  error, corrected at `254a78e`; corrected-tip CI not yet available.
- At `80ed62e`, all platform Debug/Release, sanitizer and coverage
  generation checks passed. Codecov project and patch checks failed;
  detailed numerical reports are needed to identify missing coverage.
- Added exact quadratic-identity certification for repeated conjugate
  pairs, including dense shifted/scaled cases. Numerical coordinate
  selection is followed by rigorous basis inversion. Added DP/MP C++
  and Python regressions, retaining defective-family rejection.
- The initial quadratic certificate at `20053e1` had reversed signs in
  the association of the eigenvectors with their conjugate eigenvalues.
  The existing residual regression detected the defect. Corrected the
  implementation and design without relaxing the tests; corrected-tip
  CI: at `4f2ecb8` macOS Debug and Coverage, both sanitizer checks,
  and multiple Ubuntu/Windows jobs passed; remaining jobs in progress.
  Codecov project/patch failed.
- At `d16a708` (before the dependency rebase), all five functional
  workflows passed. Add an exact rational characteristic polynomial,
  square-free reduction by polynomial gcd, and exact annihilation test.
  Certify distinct companion roots and use the polynomial quotient
  columns as eigenvectors; verified inversion establishes full rank.
- DP/MP C++ regressions cover mixed repeated real/nonreal spectra,
  nonrational conjugate roots, and a defective matrix with the same
  characteristic polynomial; Python covers mixed semisimple/defective
  cases. At `038e9b2`, macOS and Coverage passed; Ubuntu and Sanitizers
  failed, and Windows was still in progress. AddressSanitizer identified
  an out-of-bounds read in polynomial trimming: Rational equality returns
  Ariadne::Boolean, and overloaded logical operators do not short-circuit.
- Separate vector emptiness/length guards from Rational comparisons in
  trimming and the final quotient check. Add direct DP/MP polynomial
  regressions (zero remainder, mixed repeated roots, defective Jordan
  block, non-singleton input, and constant gcd). Keep all end-to-end
  tests unchanged. At `3cccada`, all five functional workflows passed,
  including Sanitizers. Codecov reported 94.28% project coverage and
  83.09038% patch coverage (232 lines missing full coverage).
- Extend the square-free point certificate to exclusively real spectra.
  Share exact polynomial and root verification, construct real candidate
  matrices, verify their inverse and sort eigenpairs by root. Preserve
  the public real result variant and existing real fast paths.
- DP/MP C++ tests cover dense repeated integer and irrational real
  spectra, inverse and eigenpair residual enclosures, and a defective
  matrix with identical characteristic polynomial. Python exercises
  real result parity and defective rejection. At `800acba`, Coverage
  and Sanitizers passed; Ubuntu, macOS and Windows workflows failed.
  The macOS Python log confirms successful real decomposition but
  reports ValueError at the end of Vector sequence iteration.
- Fix checked signed indexing for Python Vector reads to raise IndexError
  on out-of-range access, allowing normal sequence iteration. Keep the
  spectral zip regression unchanged; add DP/MP vector protocol tests.
  At `e571f0f`, Ubuntu, macOS, Coverage and Sanitizers passed.
  Windows failed with C4459 because the test's namespace-scope Status
  alias shadows template-local aliases during instantiation under /WX.
- Remove that test alias and qualify all 111 uses with
  EigenDecompositionStatus, preserving every test input and assertion.
  At `365c90e`, all five functional workflows passed. Codecov reported
  94.12% project coverage and 83.04290% patch coverage (253 lines
  missing full coverage).
- Extend the exact annihilation proof to interval boxes with fixed
  spectra: propose a square-free polynomial from the exact lower-endpoint
  matrix and verify every coefficient matrix in a sparse multivariate
  rational Horner expansion, with bounded symbolic storage. Reuse root
  isolation and the real/complex interval basis certificates on the
  original family. No correlation between independent entries is assumed.
- DP/MP C++ tests cover real and complex fixed-spectrum families, mixed
  terms that invalidate a joint family despite valid coordinate slices,
  and rejection of varying spectra. Python tests cover complex success
  and joint-family rejection. At `84a4468`, Ubuntu, macOS, Coverage
  and Sanitizers passed; Windows was still in progress. Codecov reported
  94.03% project coverage and 83.21810% patch coverage (267 lines missing
  full coverage).
- Add validated direct-sum fallback for exactly independent coordinate
  blocks. Recursively certify smaller blocks and assemble their coherent
  real or complex eigenbases. Mixed/complex results need no cross-block
  spectral separation; real results retain fixed ascending order by a
  certified merge of the ordered block lists. Reject uncertain coupling
  as evidence of independence, and reject any uncertified local basis.
- DP/MP C++ tests cover interleaved varying rotation blocks, endpoint
  root enclosures, a variable scalar, residuals/inverse products, a
  repeated dense real block plus a variable scalar, ordering conflicts,
  uncertain defective couplings and defective local members. Python
  tests cover varying complex success and coupling rejection. At `84a4468`
  and `2151360`, all five functional workflows passed. Phase 3 is
  functionally complete for the current scope; general coupled families
  with varying repeated roots and symbolic resource exhaustion remain
  potentially inconclusive.

## Phase 4 verification record

- First implementation: certify a Schur-seeded invariant graph on the
  original family, then enclose the quotient D=A22-G*A12 under the
  exact triangular similarity. Certify the spectra of R and D and
  strictly separate them by a real-centered disk. Return the full
  generalized spectral subspace, even for defective inside roots.
- Added DP/MP C++ tests for a defective double root with moving graph,
  non-coordinate conjugate plane, boundary/wrong-disk rejection, and
  invalid parameters. Added typed Python exposure and parity tests.
- At `430ac74` and `504165d`, Ubuntu, macOS, Windows, Sanitizers and
  Coverage passed. Format was not reported. Codecov at `504165d`
  reported 94.96% project coverage and 83.66228% patch coverage
  (149 lines missing full coverage).
- Select chart rows by complete-pivot elimination on the original
  Schur-selected basis. Verify the exactly permuted interval family,
  use that permutation consistently for the quotient, and restore
  the returned basis to original coordinates. Expose chart order in
  Python. The standalone fixed-chart graph interfaces are unchanged.
- Added DP/MP C++ and Python regressions for a vertical defective
  spectral subspace, including an interval-family C++ case and
  original-coordinate basis checks. Functional CI passed.
- Added a separate complementary spectral decomposition API: validate
  the Sylvester equation on the certified restriction and quotient,
  construct both invariant bases and their combined explicit inverse,
  and restore the original coordinate order.
- Added DP/MP C++ and Python regressions for a defective split with
  nonzero coupling, moving interval coupling, a permuted chart, and
  a dense case with nonzero graph and Sylvester factors. At `d4fa9d7`
  all five functional workflows failed; the C++ test reported a missing
  decomposition in the new regression. Source inspection identified a
  likely cause: an enclosure of the exactly zero graph can artificially
  perturb a defective 2x2 restriction through nonzero A12, triggering
  the inconclusive discriminant branch of Spectrum.
- Preserve the exact zero graph in the spectral path only when the
  established Krawczyk box contains it and the exact fixed-graph
  verifier proves invariance for the entire permuted input family.
  Retain all original decomposition assertions and additionally check
  the singleton graph and unperturbed restriction independently of
  the Sylvester stage. At `ee1cb6c`, Ubuntu, macOS, Sanitizers and
  Coverage passed. Windows failed to compile the new regression because
  its local `two` shadows `Ariadne::two` under MSVC C4459 and /WX.
- Rename the local constant to `two_value`, preserving all test inputs
  and assertions. At `cb61357`, Windows, Ubuntu, macOS and Sanitizers
  passed; Coverage was in progress. Codecov reported 94.64% project
  coverage and 82.55481% patch coverage (183 lines missing full coverage).
- Add ordered disjoint real-centered disk partitions: classify midpoint
  Schur blocks on each remaining quotient, validate each two-block
  decomposition, compose coherent basis/inverse enclosures, and verify
  final disk coverage. Retain the existing two-block API.
- DP/MP C++ and Python regressions cover three clusters with a defective
  block and coupled restrictions; C++ also exercises an interval family,
  reordered conjugate pairs, trivial and rejected partitions. At
  `d16a708`, all five functional workflows passed. Codecov reported
  94.46% project coverage and 82.33246% patch coverage (203 lines
  missing full coverage). User rebased onto updated interval dependency
  at `f56dfd1`; dependency-rebase CI was in progress.
- Coverage/performance finalization and more general cluster regions
  remain open.

## Phase 5 verification record

- At `2151360`, all five functional workflows passed. Codecov reported
  93.87% project coverage and 83.31409% patch coverage (289 lines with
  missing or partial coverage). Patch check still failed; actual
  benchmark timings and Format verification remain outstanding.
- Normalize extreme global scales in the square-free fallback after
  proving the original exact annihilation identity. Rescale the
  polynomial exactly before interval conversion; certify roots and
  basis on the normalized coherent family and rescale only eigenvalues.
  Moderate magnitudes retain the unscaled path. No tolerance is relaxed.
- Add direct DP/MP regressions at exact factors 2^400 and 2^-400 for a
  dense real repeated-root matrix, a dense mixed repeated-root matrix,
  a non-singleton fixed-spectrum family, and a defective coupled family.
  Check root multiplicities, original-input residuals and inverse
  enclosures. At `f83f53b`, all five functional workflows passed.
  Codecov reported 93.69% project coverage and 82.79689% patch coverage
  (310 lines with missing or partial coverage). This tests the affected
  fallback directly; general solver scaling and performance remain open.
- Share real/complex square-free column selection and first attempt
  exact positive singleton column scaling. Exclude columns containing
  the zero vector from the normalized attempt and avoid squared complex
  pivot magnitudes. Certify the selected, identically scaled basis by
  interval inversion; retry the original unscaled path on failure.
- DP/MP regressions use genuine repeated-root real and complex candidate
  directions with a scale ratio of 2^1200, verify the normalized basis
  and inverse, and reject a missing independent direction. The unscaled
  binary64 complex selector is expected to reject overflowing squared
  magnitudes. At `c929076`, all five functional workflows passed.
  Codecov reported 93.48% project coverage and 82.16390% patch coverage
  (333 lines missing or partially covered).
- Make Rouche monomial dominance robust to common-power overflow and
  underflow. Preserve the direct interval test; on failure, analytically
  cancel r^k and evaluate the relative lower/upper coefficient sums with
  outward Horner recurrences. Require the same strict inequality.
- Direct DP/MP regressions exercise radii 2^600 and 2^-600, both sides
  of the dominant term, boundary-root equalities, uncertain coefficient
  magnitudes, zero-root counts and invalid inputs. Existing end-to-end
  spectrum regressions are retained. At `6a75e45`, Ubuntu, macOS,
  Coverage and Sanitizers passed; Windows was still in progress.
  Codecov reported 93.44% project coverage and 82.18029% patch coverage
  (340 lines missing or partially covered). Robustness of the preceding
  polynomial construction and Taylor shift remains separate.
- Reduce Taylor-shift allocations: use a single reserved vector and
  update descending coefficient indices. Preserve the same outward
  interval expressions and endpoints as the two-buffer recurrence.
- Cache shifted magnitude enclosures within unchanged root groups across
  partition merges; invalidate the merged group, and recompute every
  radius bound and root count. No acceptance criterion is changed.
- DP/MP regressions compare all shifted coefficient endpoints against
  the previous two-buffer algorithm for exact, uncertain and constant
  polynomials with real and nonreal centers, and check a known exact
  cubic translation. Existing root-cluster regressions remain intact.
  All five functional workflows passed at `6a75e45` and `e9a76e9`.
  Codecov at `e9a76e9`: 93.45% project, 82.37429% patch, 340 missing
  or partially covered lines. Allocation reduction follows from the
  implementation; measured speedup and peak-memory impact remain open.
- At `458951f`, the user measured 81/81 successful default configurations
  and profiled the same workloads. Validated dense rotated 16x16 MP128
  had median 20.230 ms, including 18.980 ms verification. The existing
  nonnormal approximate strategy label omitted SHIFTED_QR.
- Extend the driver to 99 default configurations, retain workload-plan
  counting, fix SHIFTED_QR reporting, allow comparison-mode inconclusive
  outcomes and provide a CSV comparator that only reports speedups for
  matching successful outcomes. See benchmarks/README_eigen.md.
  At 5e5b559 all five functional workflows passed. User profiling
  reported 54/54 validated successes and 42/45 approximate successes:
  dense repeated real roots remained inconclusive in all three precisions.
  All four new validated workloads selected the expected strategies.
  Cross-commit comparative timings remain to be verified.
- Recover approximate repeated real point bases after the isolated-root
  QR path fails, using exact singleton lifting and the existing square-free
  certificate, then recheck rounded factors by residual and inverse tests.
  Preserve the internal real QR rejection regression; test the public
  facade and the fallback separately in DP/MP and Python, including
  semisimple irrational roots and defective controls. At `c6a4165`,
  all five functional workflows passed.
  Codecov reported 93.29% project coverage and 82.15522% patch coverage
  (361 missing or partially covered lines).
  This is a functional extension, not a numerical rank heuristic or
  a measured speedup. The user measured 99/99 successful configurations,
  including all three approximate repeated-real configurations.
- Record individual completed dispatch attempts (outcome, elapsed time,
  candidate and verification counter deltas). Distinguish the inclusive
  real-path record from its dense subattempts, and trace early failures
  of the complex and exact fallbacks. Preserve numerical criteria.
- Add benchmark --attempts (implies --profile), reporting per-stage
  medians across the same measured rounds. Add DP/MP regressions for
  stage order, successful and unsuccessful outcomes, diagnostics reset
  and exact aggregate counter accounting. All five functional workflows
  passed at `a2cf34f`, after adding the missing stage-name switch default.
  The user supplied a 99-success dispatch-level benchmark.
  Structural and nested block subattempts are not individually expanded.
- Share the public dispatch with the validated complex seed consumer, but
  disable approximate square-free real recovery for that consumer only.
  Its result could never supply complex seeds. Keep all existing numerical
  paths and original-input certificates. DP/MP regressions distinguish
  skipped real recovery from successful public approximate recovery and
  check unchanged complex candidates. All five functional workflows passed
  at `22658bf`. User dispatch-level profiling retained 99/99 successes;
  validated dense repeated real medians fell from 179.1 to 151.0 us (DP),
  386.7 to 314.5 us (MP53), and 460.4 to 382.1 us (MP128). The unsuccessful
  complex Krawczyk attempt became about 41–50% shorter.
- Share lazy numerical seed results between Similarity and real Krawczyk
  within each dense validated real attempt. Cache failures as well as
  successful numerical factors; do not cache interval proof state. Keep
  both certificate attempts and their order unchanged. DP/MP regressions
  check zero seed solves for direct Gershgorin, one reuse for symmetric
  input and two reuses for dense repeated real input; the public exact
  fallback must still succeed. At `043ab07` all five functional workflows
  passed and the user measured 99/99 successes. Validated dense repeated
  real medians fell from 151.0 to 116.8 us (DP), 314.5 to 247.3 us (MP53)
  and 382.1 to 305.6 us (MP128). The real Krawczyk attempt fell 61–65%.
  Codecov reported 93.16% project and 82.71605% patch coverage.
- Keep the actual-midpoint seed cache through the complex Krawczyk
  attempt, and move available Schur factors on all-real basis failure as
  well as on nonreal blocks. Reuse the numerical result and factors,
  never the symmetrized seed or interval proof state. Preserve the
  uncached dispatch and on-demand Schur probe where needed. DP/MP
  regressions require cache hits and compare the complex certificate
  endpoints with the uncached certificate. At `7ab2ae9` all five functional
  workflows passed; the user measured 99/99 successes. Validated dense
  repeated real medians fell from 116.8 to 89.6 us (DP), 247.3 to 183.5 us
  (MP53), and 305.6 to 220.8 us (MP128). The complex Krawczyk failed attempt
  took less than 1 us in each precision. Codecov reported 93.12% project
  and 82.71605% patch coverage.
- Reuse the original-input independent coordinate partition found by
  the validated real path. After simple complex and quadratic attempts,
  try the direct-sum certificate before global square-free work when
  a split is already known; retain square-free after structural failure.
  Avoid a redundant structural attempt on a known connected graph.
  Revalidate cached partition coverage and exact-zero cross-block entries.
  Retain the old late fallback when structure was not inspected and in
  the internal complex-only solver. DP/MP regressions verify the new
  attempt order, real ordering and rejection of stale coupled partitions.
  At `27769cb` all five functional workflows passed; Codecov project
  and patch checks failed. The user measured 99/99 successes. Profiled
  varying independent interval blocks took 238.0, 460.1 and 531.2 us
  (DP, MP53 and MP128); the global square-free attempt was absent, but
  the unsuccessful global complex Krawczyk attempt still consumed 89.0,
  139.0 and 151.6 us respectively (28.5–37.4% of total time). The
  preceding revision's corresponding timings are not recorded here.
- Move the known independent-block attempt before global complex
  Krawczyk and quadratic certificates as well. If the local proof is
  inconclusive, retain every global proof in its original relative
  order. The real and internal complex-only paths are unchanged.
  DP/MP regressions require early success without global attempts,
  preserve residual and inverse checks, and verify the full fallback
  order for overlapping real blocks. Independent repeated rotations
  now select the direct-sum strategy; the exact quadratic certificate
  remains directly tested and selected for dense repeated rotations.
  At `09b0750`, the user measured 99/99 successful configurations in
  the unprofiled Release benchmark. Varying independent interval blocks
  improved from 228.158 to 143.725 us (DP, 37.01%), 476.375 to 334.292 us
  (MP53, 29.83%), and 541.458 to 389.300 us (MP128, 28.10%). No other
  configuration regressed by 20% or more; the only regression of at
  least 10% was the DP approximate triangular 3x3 case (1.250 to 1.400
  us, new MAD 0.158 us), consistent with measurement variability on an
  unchanged path. The intervention meets the performance target.
  All five functional workflows passed. Use `09b0750` as the unprofiled baseline for the next
  algorithmic intervention.
- Keep benchmarking C++-only. Remove the Python CSV comparator; use the
  existing C++ benchmark executable and retain its raw CSV results.
  Compare matching configurations and successful outcomes, never count
  a quick inconclusive result as a speedup. Require at least 20% reduction
  in the end-to-end median on a representative affected workload for
  performance-only complexity, with no material regressions or weaker
  certification. Investigate Gershgorin's repeated reduced interval
  linear solves next; retain the Gaussian certificate as a fallback
  and assess eigenvector enclosure widths as well as running times.

- Add a strongly dominant reduced-system fast path to Gershgorin using
  one Neumann correction and an outward componentwise tail bound.
  Reuse the full row radii, preserve the eigenvalue disks and strict
  basis norm gate, and fall back per column to the original interval
  Gaussian elimination. Attempt the fast proof at orders >= 12 and
  q <= 1/16; these provisional cutoffs avoid small-system overhead and
  overly wide enclosures. DP/MP regressions compare accepted and
  rejected fast columns with the actual Gaussian reference, check
  residual and inverse enclosures, and bound total column-width growth
  on weakly coupled point and interval examples. The C++ benchmark
  optionally reports real validated eigenvector widths from the untimed
  pilot. At `7f85f91`, all five functional workflows passed. Two
  unprofiled runs returned 99/99 successes. Against `09b0750`, validated
  dense separated 16x16 median times (DP, MP53, MP128) decreased from
  0.643325, 5.261067, 7.268250 ms to 0.169908, 1.157633, 1.584825 ms
  in the first run and 0.160200, 1.146317, 1.576200 ms in the repeat
  (75.10%, 78.21%, 78.31% reductions in the repeat). Dense rotated
  16x16 decreased from 2.578467, 11.315875, 20.466892 ms to 1.835192,
  5.907042, 8.923992 ms and then 1.803375, 5.899008, 8.943625 ms
  (30.06%, 47.87%, 56.30%). The six target configurations meet the 20%
  target in both runs. Their maximum and summed eigenvector widths
  agree between the two runs, but a Gaussian baseline width comparison
  with the identical updated C++ driver is still pending. Three DP
  approximate regressions persisted versus the historical baseline:
  separated 8x8 (+47.5% in repeat), rotated 8x8 (+29.6%) and triangular
  16x16 (+30.3%). The DP validated triangular 3x3 slowdown disappeared;
  five additional DP approximate cases exceeded 20% in the repeat.
  The affected paths do not use the fast certificate. Rebuild and run
  both revisions with the same driver, compiler, dependency pins and
  flags, interleaving runs on the same machine before attributing these
  slowdowns to execution conditions or generated code. Keep the fast
  certificate provisionally; finish this comparison before another
  algorithmic intervention.

- Matched-driver Gaussian baseline at `09b0750`: all 99 configurations
  succeeded. Compared with the repeat of `7f85f91`, separated 16x16
  baseline medians 0.627117, 5.350642, 7.413325 ms decreased by 74.45%,
  78.58%, 78.74% (DP, MP53, MP128); rotated baseline medians 2.572292,
  11.575158, 20.499083 ms decreased by 29.89%, 49.04%, 56.37%.
  The sum of the 99 medians decreased from 94.396107 to 65.038364 ms
  (31.10%; equal weight per configuration, not an application speedup).
  The maximum and summed eigenvector entry widths increased by only
  0.1622% and 0.2375%, respectively, on separated 16x16 in each precision.
  All other reported width metrics, including rotated 16x16, agree
  exactly at CSV reporting precision. Retain the Neumann certificate.
  The previously observed DP approximate separated and rotated 8x8
  slowdowns are not reproduced against this refreshed baseline.
  The sole >=20% regression in the repeat is DP approximate triangular
  16x16: 24.908 us baseline, 33.433 and 33.583 us in the new runs
  (+34.2%, +34.8%). This path does not execute the Neumann proof;
  its cause is still undetermined. Investigate independently before
  declaring the performance comparison entirely regression-free.
  Lower the Neumann order cutoff from 12 to 8 as an isolated experiment.
  The dominance bound q <= 1/16, Neumann tail enclosure, Gaussian fallback
  and basis proof are unchanged. DP/MP regressions now cover order 7
  (Gaussian), 8 (fast path when eligible), and 16, including point and
  interval families and strongly coupled cases. Compare against `7f85f91`
  with the same C++ benchmark driver and --widths; retain this change only
  if representative order-8 workloads meet the 20% median reduction
  target without material regressions or loss of enclosure quality.
  At `5c5eff8`, all five functional workflows passed and the unprofiled
  benchmark returned 99/99 successes. Against the repeat of `7f85f91`,
  validated separated 8x8 medians decreased from 43.683, 353.983,
  504.658 us to 24.342, 176.075, 244.275 us (DP, MP53, MP128;
  reductions 44.28%, 50.26%, 51.60%). Rotated 8x8 decreased from
  251.758, 1014.317, 1705.500 us to 221.058, 801.192, 1196.058 us
  (12.19%, 21.01%, 29.87%). Five of six targeted configurations met
  the 20% target and none of the 99 configurations regressed by 20%
  or more. The sum of medians decreased by 2.37% (equal weight per
  configuration). Only separated 8x8 width metrics changed: maximum
  and summed widths increased by approximately 0.244% and 0.366%,
  respectively, in all three precisions. Retain the order-eight cutoff.
  The DP approximate triangular 16x16 slowdown persists relative to
  the matched Gaussian baseline (24.908 vs 33.483 us, +34.4%), and
  remains a separate investigation; it is not a new regression of
  this change. No further reduction of the order cutoff is planned
  without evidence of a worthwhile benefit.

- Profiled `f293a32` after the order-eight Gershgorin optimization:
  all 99 outcomes successful. Validated dense rotated 16x16 totals
  1.790, 5.947 and 8.974 ms (DP, MP53, MP128), of which 85.8%, 88.7%
  and 86.1% were verification. The current Similarity timer combines
  inversion, transformation, Gershgorin and lifting; separate these
  costs before selecting the next Similarity optimization. Complex
  Krawczyk consumed 88.4%, 93.0%, 95.0% of validated complex pairs
  4x4 and 85.3%, 87.1%, 84.8% of mixed 3x3; repeated mixed 5x5 spent
  42.3%, 48.8%, 46.5% in an unsuccessful complex Krawczyk attempt.
- Reuse certified conjugate eigenpairs in the complex Krawczyk proof
  on real input families. Match only mutually unique exact conjugate
  numerical roots, require a strictly nonreal certified source in its
  seed half-plane, preserve column order and normalization, and retain
  the original disjointness and inverse proof. Retry independent proofs
  using the same numerical seeds if a reused basis fails either final
  gate. Direct counters and DP/MP regressions check the number of
  individual proofs and reuses, conjugate endpoint identities, and
  overlap with independently certified eigenvalue boxes. Existing
  residual, inverse, repeated-root and defective-family checks remain.
  Compare against `5c5eff8` with the unchanged C++ benchmark driver;
  At `0745cdf`, all five functional workflows passed and the unprofiled
  benchmark returned 99/99 successes. Against `5c5eff8`, mixed complex
  3x3 medians decreased from 224.542, 680.883, 898.183 us to 182.433,
  521.033, 694.675 us (DP, MP53, MP128; 18.75%, 23.48%, 22.66%).
  Complex pairs 4x4 decreased from 543.400, 1819.850, 2562.817 us to
  348.842, 1122.208, 1593.392 us (35.80%, 38.34%, 37.83%). Varying
  independent interval blocks decreased from 144.042, 315.808,
  367.025 us to 92.500, 199.517, 236.342 us (35.78%, 36.82%, 35.61%).
  Eight configurations met the 20% target and none regressed by 20%
  or more. Sum of medians decreased from 63.497740 to 61.125931 ms
  (3.74%, equal weight per configuration). All reported real validated
  eigenvector width metrics are unchanged; the benchmark does not yet
  report complex eigenvector widths. The DP/MP proof regressions passed,
  but quantitative complex enclosure quality comparison remains open.
  Retain conjugate reuse provisionally. Before optimizing Similarity,
  profile its inversion, transformation products, Gershgorin proof and
  basis lifting separately; extend the optional untimed width metrics
  to complex validated factors to compare reuse against independent
  certification. No further algorithmic change in this milestone.

- Add diagnostic-only Similarity subtimers for point-basis construction
  and inversion, transformation products, transformed Gershgorin, and
  basis lifting. Accumulate entered phases including unsuccessful attempts;
  the counters are nested inside verification time and use no clock when
  diagnostics are disabled. The C++ benchmark reports medians of per-call
  round averages in profile mode and retains backward compatibility for
  missing counters. Extend untimed --widths metrics to real/imaginary
  component widths of validated complex vectors, eigenvalues and inverse
  vectors; retain the real vector metrics. DP/MP tests verify that profiling
  does not alter certified factors and that counters reset between calls.
  Compare complex widths against `5c5eff8` with the same updated driver,
  and profile the new head before selecting a Similarity optimization.
  No changes to certification arithmetic or dispatch. CI pending.

- Correct the benchmark aggregate initializer at `706898e`; all five
  functional workflows passed. In the profiled `c056ac9` runs, all 99
  configurations succeeded. For rotated 16x16, the combined transform
  and lift represented 38.6%, 45.4%, and 42.5% of end-to-end time (DP,
  MP53, MP128), whereas inverse construction represented 32.0%, 16.1%,
  and 13.0%. The pinned Numeric backend already uses two directed
  multiplications for point-times-interval arithmetic; its interval
  FMA is a separate multiply and add. The raw DP/MP APIs provide genuine
  directed FMA, so test directed point/interval dot-product accumulation
  rather than duplicating the scalar multiplication sign cases.
- At order >=8, try the directed point-product helper for Similarity's
  two transformation products and basis lift. Verify singleton and
  finite operands; preserve the generic product for nonpoint input or
  nonfinite/invalid results and the original generic certificate on a
  failed transformed Gershgorin proof. Leave inversion, candidate
  generation and all proof criteria unchanged. DP/MP53/MP128 tests
  compare exact signed interval products and verify cancellation with
  directed FMA. Existing decomposition tests remain; CI and matched
  unprofiled benchmark comparison pending. Retain the change only for
  a representative >=20% end-to-end benefit with acceptable widths and
  no material regressions. Use `0745cdf` as timing baseline and the
  `c056ac9` profile for subphase analysis; compare widths with the
  updated C++ driver on the previous revision. Complex width comparison
  against `5c5eff8` also remains open.

- At `086a8ee`, the unprofiled C++ benchmark returned 99/99 successes.
  Against `0745cdf`, validated rotated 8x8 medians decreased from
  222.433, 790.067, 1188.517 us to 205.575, 556.342, 956.100 us
  (DP, MP53, MP128; reductions 7.58%, 29.58%, 19.56%). Rotated 16x16
  decreased from 1831.067, 5865.525, 8884.850 us to 1685.642, 3979.658,
  7060.142 us (7.94%, 32.15%, 20.54%). Three configurations meet the
  20% target. The sum of 99 medians fell by 7.89%, from 61.126 to
  56.305 ms (equal weight per configuration, not an application speedup).
  All six target configurations have narrower vector enclosures:
  maximum width decreases by 7.80--14.38%, summed width by 7.03--9.32%.
  All other reported widths are unchanged, including the 15 validated
  complex configurations compared with the profiled `c056ac9` pilot
  widths. This does not resolve the complex width comparison against
  pre-conjugate-reuse `5c5eff8`. One configuration regressed >=20%:
  DP approximate triangular 3x3, 2.075 to 2.933 us (+41.35%), with
  MAD rising from 0.033 to 0.375 us. The path does not use fused products;
  historical measurements vary considerably and the cause remains
  unconfirmed. DP approximate triangular 16x16 also rose by 11.55%
  (33.250 to 37.092 us). Retain fused products provisionally, including
  DP for narrower enclosures, pending CI. Avoid further algorithmic
  complexity unless supported by a representative 20% end-to-end gain.

## Phase 6 stabilization

- Stop exploratory performance optimization. At `086a8ee` all five
  functional workflows passed; Codecov reported 92.74% project coverage
  (base 96.40%) and 82.71605% patch coverage (126 lines missing full
  coverage). The PR report lists invariant_subspace.hpp at 79.72%
  (28 missing, 45 partial), spectrum.hpp at 83.06% (21 missing,
  31 partial), and determinant.tpl.hpp at 95.65% (one partial).
  Coverage generation success does not imply threshold compliance.
- Add DP/MP80 proof-boundary regression for a triangular restriction
  with three repeated roots and two independent uncertain upper-row
  couplings: compare narrow and wide families for which the graph
  and Sylvester contraction bounds differ. Require successful narrow
  complementary basis, successful wide spectral subspace, and
  conservative failure of the wide complementary/complete partition
  certificate; the single-disk partition still succeeds. Also test
  a coordinate graph with a sign-changing restriction discriminant:
  the graph can be certified while the spectral subspace proof cannot.
  These are semantic tests, not coverage-only guard manipulations.
  CI and measured coverage pending. No algorithm or thresholds changed.
- Public DP/MP approximate/validated Spectrum and EigenDecomposition,
  and the three certified spectral partition APIs are exposed in Python.
  Audit remaining public diagnostic and tutorial parity separately.
  The outstanding complex width baseline and persistent DP approximate
  triangular timing discrepancy are comparison tasks, not new
  optimization targets. Obtain line-level coverage before further
  targeted regressions. PR #22 remains open; no merge yet.

### Coverage campaign: invariant_subspace.hpp

- Follow the supplied Coverage Engineering Playbook: one file at a time,
  target 100% functions, lines and branches (not regions), or stop after
  two consecutive error-free commits with valid reports and no improvement
  in any of those metrics. Classify each residual outcome, use semantic
  fixtures, and verify the delivered branch. Work on `eigen`, not main.
- At `eadd0c6` all five functional workflows passed; Codecov project
  coverage 92.79%, patch 83.40%. User's local LCOV baseline supplied on
  2026-12-04: invariant_subspace.hpp functions 18/18, lines 988/1052,
  branches 562/690. Report files do not embed the checkout SHA or build
  configuration; treat as the supplied baseline, not proven commit-level
  provenance. Correction after rereading the source and per-instantiation
  report: 1327:13 checks nonfinite row sums, not the norm rejection.
  The actual norm rejection at 1334:9 is covered (true 2/false 17 in
  each DP/MP instantiation in the latest report); no repeat needed.
- Next hypothesis: exercise outside spectrum failure in
  certified_spectral_subspace_from_schur (1166:9, true 0/false 38 in
  each DP and MP instantiation), and final spectrum failure in
  certified_spectral_clusters_from_schur (1532:9, true 0/false 9 in each).
  These are reachable conservative failures, not invalid input or
  impossible success-without-data invariants. Test an isolated scalar
  5 and D(t)=[2,1;t,2], first t=1 with successful separation and exact
  outside roots 1 and 3, then t in [-1,1] with verified invariant graph
  and inside root but an unresolved quotient discriminant. A single
  disk containing the full spectrum must also fail without certified
  root labels. Expected new coverage: both true outcomes and their
  rejection lines; do not predict exact aggregate delta from template
  records. No production changes.
- At `d07fb47`, all five functional workflows passed. User reports
  supplied 2026-12-04 15:50:17: functions 18/18, lines 990/1052,
  branches 564/690 (+2 lines, +2 branch outcomes). Both intended
  branches now have true count 1 in each DP/MP instantiation; false
  counts 39 and 9 respectively. Consecutive no-improvement commits: 0.
- Next hypothesis: cover 1317:13 in certified_spectral_decomposition_
  from_schur, true 0/false 48 in each DP/MP instantiation. This is a
  valid scaling path when the Sylvester candidate has magnitude >1.
  Use the upper triangular family [2,c;0,5] with c in [12,15], so the
  exact complementary graph H=c/3 ranges over [4,5]. The midpoint
  candidate is 4.5, and the Sylvester operator is constant -3. Assert
  successful certification, enclosure of both endpoints, residual and
  both inverse products. Expect the missing true outcome and its scale
  assignment line to become covered.
- A clean local rebuild of `abef40c` measured 18/18 functions, 992/1052
  lines, and 565/690 branch outcomes. The scaling branch ran once in both
  DP and MP. The supplied reports measured 18/18, 990/1052, and 564/690.
- Subsequent tests cover steep and pivoted graph charts, invalid supplied
  graph domains, exact-zero invariance, disk arguments and proof limits,
  exhaustion of the remaining spectrum, and inconclusive midpoint Schur.
  The Schur/Spectrum cleanup removes checks for missing data on success
  and for a malformed selected basis. The producers always return populated
  data on success and the leading Schur prefix has n rows and positive width.
- Final local LLVM summary on AppleClang 21 in Debug with coverage, warnings
  as errors and Python bindings enabled: 18/18 functions, 1002/1052 lines
  and 597/676 branch outcomes. All 27 C++ and six Python tests passed.
  The tests added 39 covered branch outcomes against the rebuilt baseline,
  and the invariant cleanup removed seven conditions with impossible
  outcomes from the branch denominator. The last two measured test commits
  exercised binary64 residual and disk arithmetic limits, with MP controls.
  Both reports left the three summary metrics unchanged. The remaining
  50 lines and 79 branch outcomes include numerical intermediate and
  certification checks whose reachability still needs investigation.

- MSVC Debug reported C4459 because test locals hid `Ariadne::two` and
  `Ariadne::infinity`. Renaming the locals restored the x86 and Arm Debug
  builds under warnings as errors. All five functional workflows passed
  on the correction `c261028`.
- The next local coverage pass started from `c3f7d5e`. Tests added eight
  covered branch outcomes and two executed lines for inverted intervals,
  invalid Schur requests in both precisions, and the graph residual
  tolerance beyond binary64's range. The fixed-chart inverse and box
  restriction cases exercised distinct numerical failures without
  changing the official summary. Five redundant checks followed from
  finite powers of two derived from machine epsilon, the positive
  Sylvester radius floor, finite input midpoints under negation, and
  strict disjointness with an infinite sum of radii.
- This pass measured 18/18 functions, 1000/1044 lines and 600/666 branch
  outcomes with the same local build configuration. All 33 tests passed.
  The last two measured test commits covered subnormal Riccati gaps and
  large Newton graph enclosures with multiprecision controls. Both valid
  reports left the summary metrics unchanged. The remaining 44 lines
  and 66 outcomes still include unresolved numerical checks.

- A third pass started from `8652192` at 18/18 functions, 1000/1044
  lines and 600/666 branch outcomes. In the fixed and nearby graph
  proofs and the Schur and Sylvester arithmetic, returned finite
  FloatMP intermediates follow from finite operands and checked
  nonzero divisors. FloatMP exponent overflow still propagates as
  before. Binary64 range checks and input validation remain active.
  The checked Riccati Jacobian also establishes finiteness of the
  quotient entries and the Sylvester diagonal differences.
- Tests with an upper triangular nonnormal restriction made binary64
  overflow a single Sylvester defect entry or the sum of two finite
  entries, while preserving the spectral subspace certificate. A
  separate test reached the strict-inclusion gate with contraction
  norm 1 - 2^-53. Binary64 could not prove interior inclusion and MP
  certified the complementary graph. A finite coupling interval also
  overflowed the binary64 midpoint sum during cluster selection.
- The local LLVM summary reached 18/18 functions, 1055/1087 lines
  and 583/622 branch outcomes (93.73%). All 33 tests passed. The
  remaining uncovered counts are 32 lines and 39 branch outcomes.
  The last two test reports left the summary metrics unchanged while
  checking the same extreme midpoint through both Schur graph APIs
  and the smallest positive binary64 squared disk radius.

## Finalization after local coverage campaign

- Resume from `570e85e` on eigen, 129 commits ahead of main and zero
  behind. All five functional workflows passed. The user accepted the
  achieved coverage on 2026-12-05; no further coverage campaign or changes
  to Codecov thresholds. Preserve the local numerical fixes.
- Remove temporary solver diagnostics, including strategy/stage enums,
  timings, attempt traces, cache-hit counters, pointer parameters and
  the public profiling overload. Retain all algorithmic dispatch, proof
  gates, per-input caches and conjugate reuse. The C++ benchmark retains
  the unprofiled CSV schema, status checks, statistics and width metrics;
  remove the profiling CLI and reporting. Replace diagnostic-specific
  assertions with semantic checks and direct cache/algorithm tests where
  applicable. Historical profiling measurements above remain historical.
  CI and unprofiled comparison with `570e85e` pending. Tests retain
  direct cache-state observations and independent conjugate certificates;
  the original dense and symmetric numerical fixtures remain in use.
- At `41c8678`, the user accepted the diagnostic cleanup; macOS,
  Ubuntu, Sanitizers and Coverage passed, Windows was still running
  at inspection. No reopening of the coverage campaign.
- Add Python Schur and invariant graph parity without exposing the
  removed diagnostics. Register DP/MP approximate and validated Schur
  result types and block/subspace methods; validated Schur remains
  inconclusive. Bind coordinate, fixed graph, local graph, approximate
  Schur-seeded and both certified Schur-seeded graph overloads. Expose
  the nested chart graph without removing the existing flattened fields.
  Keep registration in a separate translation unit. Add DP/MP Python
  tests of Schur factorization, block selection and reordering, whole
  conjugate blocks, original-family graph proofs and rejection.
  CI pending. No C++ algorithm or benchmark changes.
- At `aa0e065`, Python parity was accepted by the user; macOS,
  Ubuntu, Sanitizers and Coverage passed, Windows was still running
  at inspection.
- Extend the existing standalone C++ and Python tutorials with matching
  DP/MP80 examples for Spectrum without an eigenbasis, real Schur and
  all public block/subspace operations, fixed and local invariant graphs,
  both Schur-seeded graph overloads and all three spectral partition
  APIs. Preserve the earlier eigenpair and ordinary algebra examples.
  Explain the approximate/validated distinction and expected failures.
  Update tutorial README; no solver, binding or benchmark changes.
  The existing tutorial CI steps build/run the installed C++ and Python
  examples. New tutorial execution pending.
- Next: numerical comparisons and final documentation/format/CI review.

Keep the roadmap current at each functional milestone. Update the design
reference when functionality or mathematical contracts change, not for
test-only changes.
