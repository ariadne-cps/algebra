# Spectral decompositions and invariant subspaces

## Scope and design principles

Ariadne Algebra offers spectral analysis for real square matrices at a selected numeric precision. Three mathematical requests are intentionally distinct:

1. **Spectrum:** compute the complete multiset of eigenvalues, counting algebraic multiplicity, in complex coordinates. A spectrum does not entail an eigenvector basis.
2. **Real Schur decomposition and invariant subspaces:** represent the action of a matrix in orthogonal, real quasi-triangular coordinates and select real invariant spaces without requiring diagonalizability.
3. **Eigendecomposition:** find a full, invertible eigenvector basis (real when possible, complex when necessary). Success requires more than knowing all eigenvalues.

Interval input represents an entire family of real matrices, not a single midpoint matrix. A validated success must apply to **every** represented point matrix, under the explicitly stated hypotheses. An approximate candidate, an estimated residual, and a rounded Schur factorization are not by themselves interval proofs.

The implementation is a self-contained Algebra layer. It does not depend on partial differential equations, a particular dynamical system, or the `equation-solving` repository. Numerical candidate generation and rigorous validation are separate stages. Failure to establish a sufficient condition means **inconclusive**, not proof of mathematical nonexistence.

All descriptions below refer to the interfaces and behavior actually provided by the C++ implementation. The API is template-based and uses types from the lower Numeric/Interval stack.

## Arithmetic and result conventions

The primary interfaces are parameterized by `P`, the arithmetic paradigm, and `PR`, the underlying precision representation:

- `ApproximateTag` with `FloatApproximation<PR>` computes floating-point approximations. The supported precision types include `DoublePrecision` and `MultiplePrecision`.
- `ValidatedTag` with `FloatBounds<PR>` computes outward-rounded interval enclosures and only reports validated success for supported proof strategies.
- `Matrix<X>` and `Vector<X>` provide the real-valued algebra containers. Complex eigenvalues use `Complex<X>`; a dedicated internal `detail::ComplexMatrix<X>` is used for complex eigenvector storage, because the generic matrix container does not yet provide the required complex-scalar behavior.

The three solver status types are `SpectralStatus`, `SchurStatus`, and `EigenDecompositionStatus`. Each exposes `SUCCESS`, `INCONCLUSIVE`, and `UNSUPPORTED_DIMENSION`, with operation-specific meanings. All solver results carry data only on success. A zero-order matrix is unsupported; non-square matrices violate preconditions. For valid positive orders, inconclusive outcomes may arise from unavailable validation, nonfinite coefficients, numerical conditioning, undecidable interval comparisons, or failure of a sufficient proof criterion.

**Family semantics.** For an interval matrix `A`, each member `A_real` is a separate real matrix obtained by choosing entries within the input intervals. A validated result promises a suitable coherent choice of eigenvalues, eigenvectors, or invariant graph **for each** `A_real`. Independent choices of all entries of the returned interval containers do *not* necessarily reproduce exact matrix identities; the witnesses are correlated.

### Functional map

| Request | Principal C++ interface | Successful result | Validated support |
| --- | --- | --- | --- |
| All eigenvalues, with repetitions | `Spectrum<P,PR>` | Complex eigenvalue multiset | Structural scalar/2-by-2 cases and dense root-count certificates, including clusters |
| Real Schur form | `SchurDecomposition<P,PR>` | Real `Q`, quasi-triangular `T`, block sizes | No validated Schur backend |
| Full eigenvector basis | `EigenDecomposition<P,PR>` | Real or complex basis, selected by result variant | Real certificates, simple complex eigenpair certificates, and exact annihilating-polynomial complex bases |
| Leading or selected Schur invariant subspace | `SchurDecompositionData` methods | Approximate real basis and restriction | No, not from Schur factors alone |
| Exact coordinate invariant subspace | `certified_coordinate_invariant_subspace` | Fixed coordinate basis and interval restriction | Yes |
| Fixed invariant graph | `certified_invariant_graph` | Fixed graph basis and interval restriction | Yes, under exact-zero interval residual conditions |
| Locally unique invariant graph family | `certified_invariant_graph_near` | Enclosures of graphs varying with the input matrix | Yes, via interval Krawczyk inclusion and contraction |
| Schur-based invariant graph discovery | `approximate_invariant_graph_from_schur`, `certified_invariant_graph_from_schur` | Approximate graph or strictly verified family enclosure | Only the latter, after rigorous verification |
| Isolated real spectral subspace | `certified_spectral_subspace_from_schur` | Graph basis, restriction, quotient and inside/outside root enclosures | Yes, strict disk separation of both certified spectra |
| Complementary spectral subspaces | `certified_spectral_decomposition_from_schur` | Both invariant bases, inverse combined basis and restriction blocks | Yes, disk separation and validated Sylvester enclosure |
| Complete spectral cluster partition | `certified_spectral_clusters_from_schur` | Ordered restrictions, root lists, combined basis and inverse | Yes, composition of validated two-block splits and final disk inclusion |
| Root-map primitives | `interval_newton_image`, `krawczyk_image`, `krawczyk_certifies_unique_root` | Images or a sufficient existence/uniqueness certificate | The certification predicate requires validated arithmetic |

## Complete spectra: `spectrum.hpp`

### API and semantics

`Spectrum<P,PR>(precision)(A)` returns `SpectrumResult<P,PR>` with a status and, on success, a `SpectrumData<P,PR>` holding `std::vector<Complex<FloatType<P,PR>>> eigenvalues`.

An `n`-by-`n` success supplies **exactly `n` roots counted with algebraic multiplicity**, represented in complex coordinates even when every eigenvalue is real. It does not provide right or left eigenvectors and makes no diagonalizability claim. Eigenvalue order is not a public invariant: structure-preserving cases may keep coordinate or block order, and intervals for distinct labels may overlap.

For `ValidatedTag`, success means that every real matrix in the input family has a complete eigenvalue multiset that can be labeled inside the reported complex rectangles, with multiplicity. For `ApproximateTag`, it means an approximate complete spectrum has been computed, not a rigorous enclosure.

### Structural decomposition

The implementation avoids a dense QR reduction whenever matrix structure gives a simpler spectral factorization:

- **Order one:** the only diagonal coefficient is the eigenvalue.
- **Order two:** the characteristic polynomial is evaluated with the stable real discriminant
  `Delta = (a-d)^2 + 4*b*c`. A strictly negative discriminant yields a complex-conjugate pair; a strictly positive discriminant yields two real roots; a proven zero discriminant yields a repeated root. A sign-indeterminate interval discriminant is inconclusive. The positive-discriminant real-root formula chooses a trace-dependent evaluation to avoid cancellation and uses the determinant for the companion root when appropriate.
- **Triangular matrices:** if all coefficients on one side of the diagonal are provably zero, the diagonal supplies the full spectrum, including repetitions, for any positive order.
- **General reducible matrices:** a directed structural graph contains an edge `i -> j` for every coefficient not provably *exactly* zero. Reachability, strongly connected components (SCCs), and topological sorting of the component condensation graph identify a simultaneous row/column permutation into block upper-triangular form. Since the characteristic polynomial factors across diagonal SCC blocks, each component can be solved independently.

A scalar SCC is read directly. A two-dimensional SCC uses the quadratic solver. For higher-order SCCs, the approximate paradigm uses the real Schur backend and extracts eigenvalues from its one- and two-dimensional diagonal blocks. The validated paradigm uses midpoint Schur roots only as candidate centers for a separate characteristic-polynomial root-count certificate. A wide interval that merely contains zero **must not** be mistaken for an absent structural edge.

### Validated dense spectrum

For each higher-order SCC, Faddeev–LeVerrier encloses the coefficients of the monic characteristic polynomial of every represented matrix. The recurrence is shared with the validated determinant. Approximate midpoint Schur roots seed singleton complex centers. For each center c, a complex interval Horner shift encloses the coefficients a_j of p(c+w). On the circle |w|=r, the sufficient strict inequality

    lower(|a_k|) r^k > sum_{j != k} upper(|a_j|) r^j

certifies exactly k roots inside the disk by Rouché's theorem, counted with algebraic multiplicity. The bound is evaluated in outward-rounded interval arithmetic. If the direct products are inconclusive, divide the inequality analytically by the strictly positive common factor r^k. Compare the lower magnitude bound of a_k with the upper bound of sum_(j<k) |a_j|/r^(k-j) + sum_(j>k) |a_j| r^(j-k), evaluated by two directed Horner recurrences without forming r^k. For contracting steps, divide or multiply before adding to avoid unnecessary intermediate overflow. Strict dominance is still required; an equality, nonfinite intermediate, or undecidable inequality does not establish a count. This recovers some root counts lost solely through the dynamic range of the common power, but cannot repair an already nonfinite characteristic-polynomial coefficient or Taylor-shift magnitude. First attempt the separated-root path (k=1) for every seed. If it is inconclusive, progressively merge unresolved seed groups with the nearest neighboring group and retry counts equal to group cardinalities. Group centers are singleton rounded means; bounded radius searches use precision slack and seed spread as heuristics. The Taylor shift is evaluated in place from high to low coefficient indices, preserving the original interval expressions with one reserved coefficient vector. During cluster merging, retain the translated magnitude enclosures for groups whose seed indices and centers are unchanged; invalidate the merged group's cache. Recompute the radius bound and verify dominance afresh for every group in every partition. No disk certificate is reused under a changed separation limit. Each radius is limited by one quarter of every inter-center distance, using rigorous lower bounds. A successful partition has disjoint disks whose counts sum to n, establishing completeness for every represented matrix.

A k-root disk is represented by k copies of its rectangular hull in the existing SpectrumData multiset. The copies are labels, not a claim that the roots are equal, or that their geometric multiplicity is k. Real-centered one-root disks give real roots by conjugation symmetry; real-centered multiple-root disks retain their imaginary intervals.

If the seed partition cannot be certified, or midpoint Schur fails, a final single-cluster attempt uses the trace divided by n as the numerical center. It requires a strict n-root dominance certificate, and limits the radius to (1+|center|)/4 to avoid returning an indiscriminately broad whole-spectrum enclosure. This bound is a conservative search policy, not a mathematical necessity.

This certificate does not require an eigenbasis or assume the numerical Schur factors are exact. Wide coefficient enclosures, poorly localized or unresolved clusters, or failed candidate generation can still cause INCONCLUSIVE. The dense characteristic-polynomial recurrence costs O(n^4) arithmetic and may suffer dependency overestimation, so structural cases retain priority.

The global computation rejects nonfinite inputs and nonfinite computed roots. A defective matrix may still have a successful complete spectrum because eigenvector completeness is not part of this contract.

## Real Schur decomposition: `schur_decomposition.hpp`

### Factorization and block data

`SchurDecomposition<P,PR>(precision)(A)` returns `SchurDecompositionResult<P,PR>`. On approximate success, the `SchurDecompositionData<P,PR>` contains:

- `orthogonal`: real `n x n` matrix `Q`;
- `quasi_triangular`: real `n x n` upper quasi-triangular matrix `T`;
- `block_sizes`: an exhaustive sequence of adjacent diagonal block widths, each `1` or `2`.

The intended real Schur relation is `A Q ~= Q T`, with `Q^T Q ~= I`. A scalar block represents a real eigenvalue; a nontrivial two-dimensional block represents a conjugate nonreal pair. Schur form exists independently of a complete eigenvector basis, including for defective matrices. The returned factors are **numerical approximations**. `SchurDecomposition<ValidatedTag,PR>` has no general validated implementation and is inconclusive for positive-dimensional inputs.

### Numerical method

The solver uses real arithmetic throughout:

1. **Householder Hessenberg reduction.** Orthogonal similarities reduce `A` to a matrix with zero entries below the first subdiagonal, accumulating the corresponding transformation into `Q`.
2. **Shifted QR and deflation.** A real trailing pair selects a Wilkinson-type single shift; a conjugate trailing pair selects the real implicit Francis double shift, chasing the induced bulge with short Householder reflectors. Subdiagonal entries below precision- and scale-dependent tolerances are deflated.
3. **Real block completion.** A remaining real-spectrum two-by-two block can be orthogonally triangularized even if the associated repeated eigenvalue is defective. A nonreal pair remains an intact two-by-two block. The finite computation has an iteration bound.

The design favors a single real QR/Hessenberg implementation, independent of whether the result will later feed Spectrum, real eigendecomposition, or complex eigenvector extraction. Deflation thresholds and numerical orthogonality are **not** interval certificates. Arithmetic overflow, unstable transformations, or exhaustion of the iteration budget can be inconclusive.

### Invariant-subspace operations on Schur factors

The following operations belong to `SchurDecompositionData<P,PR>`, produce approximate real spaces, and accept a precision argument:

- `leading_invariant_subspace(block_count, precision)` extracts the span of the first **complete** Schur blocks. If `Q = [Q1 Q2]` and the leading square block of `T` is `B`, the returned `basis = Q1` and `restriction = B` satisfy `A Q1 ~= Q1 B`. A two-dimensional conjugate block is indivisible.
- `reorder_blocks(order, precision)` accepts a permutation of all original Schur block indices and attempts adjacent block exchanges. Each exchange solves the small Sylvester equation `A_block X - X B_block = -C`, builds an orthogonal local transform, and checks conditioning, resulting block structure and numerical factorization. It returns independently owned reordered factors or no value; the original factors are not modified.
- `selected_invariant_subspace(selected_blocks, precision)` moves the requested complete blocks to the leading positions and extracts their real invariant span. Empty, duplicated, invalid, or numerically inseparable selections are inconclusive.
- `invariant_subspace_in_real_disk(center, radius, precision)` selects complete Schur blocks lying strictly inside a complex-plane disk centered on the **real axis**. Such a disk is closed under conjugation, so an entire conjugate pair is selected or excluded together. Blocks too close to the disk boundary are not classified as rigorously inside or outside.

The Schur-reordering implementation uses small real Sylvester systems and a conservative conditioning gate. Its selected spaces can include repeated eigenvalues, nonreal pairs, and non-diagonalizable restrictions; they should not be confused with individual eigenvectors, exact invariant subspaces, or certified spectral projectors.

## Full eigenbasis: `eigen_decomposition.hpp` and `eigen_decomposition.tpl.hpp`

### Unified public entry point

`EigenDecomposition<P,PR>(precision)(A)` computes a full basis without requiring the caller to choose in advance between real and complex coefficients. The overload accepting `EigenDecompositionDiagnostics*` collects optional per-call statistics.

`EigenDecompositionResult<P,PR>` contains:

- `status` of type `EigenDecompositionStatus`;
- `data`, an optional variant of **real** and **complex** factor types;
- `real_data()` and `complex_data()`, which return pointers to the active representation or `nullptr` when that representation is absent.

A successful real result contains `detail::EigenDecompositionData<P,PR>` with real eigenvalues and an `n x n` eigenvector matrix whose columns correspond to those eigenvalues. Its `diagonal_matrix()` constructs the diagonal eigenvalue factor `D`. Its `inverse_eigenvector_matrix()` attempts to compute `V^{-1}` and may return no value; an interval enclosure of a coherent eigenbasis does not automatically make the entire independent-entry interval matrix invertible.

A successful complex result contains `detail::ComplexEigenDecompositionData<P,PR>`: complex eigenvalues, complex eigenvectors as columns, and a complex inverse basis, checked numerically or enclosed rigorously according to the paradigm. This complex implementation is an internal engine, not a second user-facing decomposer.

`SUCCESS` asserts an established full eigenbasis according to the requested paradigm. `INCONCLUSIVE` never asserts mathematical non-diagonalizability. In particular, a defective matrix has no full basis, whereas a diagonalizable matrix with tightly clustered or repeated eigenvalues may defeat the implemented sufficient numerical criteria.

### Real-first dispatch

A real basis is preferred and returned directly; real successes do **not** allocate a complex matrix or invoke complex arithmetic. The specialized real engine is internal to the unified solver. Its available strategies are:

- **Analytic and structural cases:** scalar and two-by-two matrices, exact diagonal and triangular structures, structural permutations, block-diagonal assembly, and strongly connected block-upper-triangular decompositions. Exact repetitions can succeed when a compatible full basis can be constructed; defective coupling is not silently accepted.
- **Dense symmetric approximate case:** Jacobi plane rotations accumulate an approximately orthogonal real eigenbasis and are suitable even when eigenvalues repeat, subject to numerical convergence/acceptance.
- **Dense nonsymmetric approximate case:** the real Schur factors supply real eigenvalue and eigenvector candidates; block back-substitution and Newton refinement act on the original eigenpair equations. Only a complete, numerically acceptable real basis yields success.
- **Validated Gershgorin separation:** disjoint, outward-rounded eigenvalue disks plus verified eigenvector construction establish sufficient conditions for distinct real eigenpairs. For each disk i, the reduced system `(lambda_i I - A_without_i) w = A_without_i,i` has a unique solution with the omitted eigenvector component fixed to one. For sufficiently large, strongly dominant systems, write `w=z+Tw`, with `z=D^{-1}b` and `T=D^{-1}A_reduced_offdiag`. The full row-radius bounds already used for the disks give outward row bounds `q_r` on `T`, and `q=max(q_r)`. The interval vector `y=Tz` and the componentwise tail bound `q_r max_j |y_j|/(1-q)` enclose `w=z+y+T(I-T)^{-1}y`, uniformly for the original family and all eigenvalues in the disk. The fast attempt requires finite bounds and `q <= 1/16`; the order threshold (8) and stronger dominance cutoff are conservative performance and width heuristics, not relaxed proof criteria. A nonfinite result, rejected fast column or failure of its strict column norm gate invokes the original interval Gaussian elimination for that column. The original final strict `||V-I||_1 < 1` basis test before column ordering is unchanged. The fast path uses O(n^2) interval operations per column, hence O(n^3) for all columns when accepted; the Gaussian fallback remains O(n^4). Eigenvalue disks and unit-pivot normalization are unchanged, but eigenvector enclosure widths need not coincide with the Gaussian result.
- **Validated similarity:** a numerical basis, obtained from the input matrix, proposes a transformation; interval-verified inversion and Gershgorin separation on the rigorously transformed original interval family establish the certificate. For orders at least eight, try directed fused dot products when one matrix operand is finite and point-valued. For each point coefficient, its sign determines which interval endpoint contributes to each directed accumulator. Raw downward and upward FMA bound the respective exact endpoint sums, without an intermediate rounded product. The basis is point-valued by construction, while the original input must pass the singleton check; nonpoint, invalid or nonfinite operands/results fall back to the generic product. If Gershgorin on the fused transformation fails, retry the original generic transformation using the same certified inverse. No assumption of exact orthogonality or change to the proof criteria is made. The crossover is a provisional performance heuristic.
- **Validated Krawczyk:** approximate eigenpairs seed normalized eigenpair equations. A validated Jacobian enclosure and strict interval fixed-point checks can certify individual real eigenpairs and their coherent full basis.

For a real diagonalization the eigenpair relation is `A V = V D` and `V` must be invertible. Validated success supplies enclosures of the corresponding eigenpairs for each represented input matrix; an unchecked small residual from a midpoint calculation cannot establish this property.

### Complex fallback

If the approximate real solver is inconclusive, the facade considers complex diagonalization **only if** the real Schur representation contains at least one nonreal conjugate two-by-two block. It reuses Schur factors from the real attempt when available; otherwise it obtains a Schur form on demand. It does not rerun QR merely to extract complex eigenvectors.

The internal solver extracts scalar roots and conjugate pairs from the real Schur blocks, solves triangular block systems over complex coefficients, lifts vectors by `Q`, checks separation and finite values, and verifies original-matrix eigenpair residuals. A pivoted complex Gauss-Jordan inverse and checks of both `V V^{-1}` and `V^{-1} V` are required before approximate success. For numerically repeated roots, a separate fallback groups nearby Schur candidates and computes the numerical nullspace of the original A-lambda I using complete-pivot complex elimination. A group of m roots must have numerical rank n-m; the free coordinates provide m independent candidates. All columns remain subject to the original-matrix residual and full inverse-basis checks, and supplied Schur factors must remain numerically consistent. Numerical grouping does not establish exact equality or exact multiplicities; defective or ill-conditioned cases remain inconclusive when the rank or residual tests fail.

**Validated complex fallback.** After an inconclusive real attempt and any applicable early independent-block certificate, the midpoint complex basis supplies numerical seeds only. For each eigenpair select a nonzero pivot and normalize it to 1+0i. The unknowns are the real and imaginary parts of the eigenvalue and of the remaining n-1 vector coordinates. The 2n real equations express A*v-lambda*v=0. The analytic Jacobian is evaluated over a trial box using the original interval matrix; a midpoint inverse supplies a preconditioner. Strict Krawczyk inclusion and contraction certify a normalized eigenpair for every represented matrix. Mutually unique exact conjugate matches among the numerical eigenvalues select candidate columns for reuse, without establishing any spectral equality. When the earlier column has a certified imaginary interval strictly in its seed's half-plane, conjugate its entire eigenpair enclosure into the original position of its partner: since every represented A is real and the normalization is one, this proves the partner for the same A. Real, ambiguous or unmatched seeds retain independent certification. Pairwise disjoint eigenvalue rectangles establish n distinct roots. If separation or the final inverse certificate fails after any reuse, retry independent certification of every column using the same numerical candidates. A failure of an independently attempted column is unaffected by earlier reuse. No proof criterion is relaxed. Finally, interval inversion of the realified basis [Re V, -Im V; Im V, Re V] encloses the complex inverse. Every stage must succeed; repeated or unresolved clusters may defeat this simple-root method. The inverse requirement is stronger than pointwise invertibility.

**Validated repeated conjugate pairs.** As a separate fallback, let a=trace(A)/n and B=A-aI. Require singleton a and b²>0 and verify B²=-b² I exactly (singleton interval entries) on the original family. For any coordinate e_j, the vectors B e_j ± i b e_j belong to the two conjugate eigenspaces, with eigenvalues a ± i b, respectively, by the quadratic identity. Numerical orthogonalization selects n/2 coordinate pairs; a rigorous realified inverse proves independence of all n complex columns. The identity has distinct roots and thus implies semisimplicity. Interval square-root enclosures are allowed for b. No conclusion of exact equality or semisimplicity is drawn from numerical root clusters. This certificate is sufficient, not general; arbitrary repeated spectra and families that include defective members can still be inconclusive.

### Diagnostics and performance boundary

**Validated real and mixed repeated point spectra.** If the simple-root, quadratic and applicable early independent-block certificates are inconclusive, finite singleton inputs admit an exact rational characteristic polynomial c, computed by the Faddeev-LeVerrier recurrence without floating-point rounding. Form its monic square-free part p=c/gcd(c,c') by exact polynomial division. A nonconstant gcd establishes that repetitions occur; require p(A)=0 exactly by rational Horner evaluation. Since p is square-free, this identity proves semisimplicity over C; a defective matrix with the same characteristic polynomial cannot pass. This fallback does not identify repeated roots from numerical distances.

Construct a validated companion matrix for p (outward coefficient conversion), certify its complete spectrum, and require pairwise disjoint root rectangles. For a real result, all imaginary intervals must be exactly zero; for a complex result, at least one root must be provably nonreal. For each exact root lambda, synthetic division yields q_lambda(t)=p(t)/(t-lambda); since (A-lambda I)q_lambda(A)=0, every column of q_lambda(A) is an eigenvector or zero. Enclose these columns by interval Horner evaluation and select n columns by complete-pivot elimination of their midpoint rectangular matrix. The numerical selection is not a rank certificate: verified inversion of the selected real basis (or its realification for complex factors) establishes independence and thus a complete eigenbasis, with multiplicities given by the selected column labels. Coefficients and roots need not be representable exactly at the working precision. The original quadratic proof and real fast paths remain unchanged. The real square-free fallback constructs real candidate matrices, sorts selected root labels in ascending order, and returns the existing real result variant. The internal complex-only interface still rejects purely real spectra. Unresolved root rectangles and ill-conditioned candidate bases can remain inconclusive. The additional exact rational computation may be expensive for large matrices; no performance bound beyond the finite algebraic algorithm is claimed.

**Approximate repeated real point spectra.** If the existing real path is inconclusive and the Schur candidate does not indicate a nonreal block, the public approximate facade may lift the stored floating entries to exact singleton intervals and invoke the square-free certificate directly. This proves semisimplicity of the represented point matrix, not an unknown matrix that was rounded to it. Only a certified real result is used. Convert the certified factors to their floating midpoints, retaining ascending root order, then check original-input eigenpair residuals and both numerical inverse products with the existing nonsymmetric scale-relative budgets. The returned result is approximate, not a certificate. No recursive call to the validated public facade or relaxed root-clustering tolerance is needed. The internal real QR path and ordinary successful paths are unchanged. Internally certified candidate generation is charged to approximate candidate time. The validated complex Krawczyk seed consumer uses the same internal numerical dispatch but disables approximate square-free real recovery: any real factors would be discarded by this consumer. The validated square-free certificate remains available on the original input, and the public approximate facade still enables real recovery. Exact rational work can be expensive; repetitions destroyed by prior rounding, unresolved root isolation and midpoint conditioning remain limitations.

**Validated interval boxes with a common square-free polynomial.** For a non-singleton family, use the exact lower-endpoint matrix A0 to propose p by the same rational characteristic-polynomial reduction and exact annihilation test. Write A=A0+sum_j x_j E_j, with one independent formal variable per non-singleton entry and E_j its coordinate matrix. Evaluate p(A) by exact rational Horner expansion, accumulating coefficient matrices indexed by canonical monomials (sorted multisets of variable indices). All coefficient matrices, including mixed and higher-power terms, must vanish; zero coefficients are removed exactly. The identity then holds for every matrix in the box, not merely sampled members. The original verified root and basis construction works with the whole interval input: for every point A, the polynomial quotient columns are genuine eigenvectors and the same selected column indices yield a verified nonsingular basis. Consequently the selected root multiplicities are fixed across the family. The proof does not assume equality or correlation between different interval entries. It can certify varying eigenvectors with fixed repeated roots, but does not generally certify varying repeated eigenvalues. Symbolic expansion is bounded to 256 monomials and 65,536 rational coefficient slots per expansion; exceeding either limit returns inconclusive. The point-matrix algorithm has no such new expansion limit.

**Independent spectral blocks with varying roots.** The validated public solver reuses the exact connected components of the undirected structural nonzero graph already detected in its real path. After the unsuccessful real path, try an existing independent partition before any global complex Krawczyk, quadratic or square-free certificate. Recheck that the supplied partition covers the coordinates uniquely and that all cross-block entries are exactly zero. A connected graph cannot yield this certificate. If the partition was not detected earlier, keep the late structural fallback; if the early block attempt fails, retain the original global complex Krawczyk, quadratic and square-free attempts in that order. The internal complex-only solver retains its existing fallback order. Only singleton zero entries separate blocks. Each strictly smaller coordinate block is certified by the public eigensolver on its original interval entries. The direct sum of the coherent bases and the corresponding direct sum of their inverses, restored to original coordinates, gives a complete complex basis whenever at least one block has complex factors. Real factors are embedded with exactly zero imaginary parts; their inverse must also be certified. Unlike simple-root inclusion, this structural proof requires no spectral separation between distinct blocks: independently varying roots can coincide or cross without losing geometric multiplicity. For purely real factors, merge the already ordered block lists only when cross-block intervals are strictly separated or equal singletons, retaining the existing fixed ascending-order contract. The proof does not assume that equal interval bounds describe correlated eigenvalues. An uncertain off-block coupling connects components and cannot be discarded. Failure of any local certificate is inconclusive.

**Scale robustness of square-free certificates.** Preserve exact annihilation of the original point matrix or interval family. When its largest absolute entry exceeds 16 or is positive and below 1/16, choose a positive singleton scale s (prefer a power of two, using the exact largest magnitude after at most 2048 scaling steps). Work with the outward enclosure of B=A/s and the exact monic polynomial p_s(t)=p(s*t)/s^d, where d is the degree of p. Convert coefficients to intervals only after the rational divisions by powers of s. Root isolation, polynomial quotient evaluation and basis inversion use the normalized problem. Rescale eigenvalue enclosures by s with directed arithmetic and reject nonfinite results; the basis and its inverse are unchanged. The identity holds for the coherent scaled members, not necessarily every independent entry choice of the rounded normalized box. This avoids overflow/underflow of floating polynomial coefficients and matrix powers due solely to global scale. It does not repair intrinsically ill-conditioned spectra or bound the cost of the original exact rational proof.

**Column scaling and candidate selection.** The square-free real and complex basis constructors share a complete-pivot column selector. First try normalized candidates: the positive singleton divisor is the maximum outward absolute component bound of the original column (over both real and imaginary parts for complex columns). Columns whose interval components all contain zero are omitted in this attempt, since the independent interval column box then includes the zero vector and cannot belong to a uniformly invertible independent interval basis. The normalized complex pivot magnitude is the maximum of the absolute real and imaginary components, rather than a squared modulus; this avoids underflow and overflow in the pivot comparison. Numerical selection proposes column indices only. Build the actual interval basis from the original coherent polynomial quotient columns divided by the same fixed singleton divisors, preserving the eigenpair identity. Require verified real or realified complex inversion as before. If selection or certification fails, retry the original unscaled complete-pivot selection and verification, reusing the existing candidate enclosures. No rank or residual tolerance is relaxed, and no new acceptance is inferred from scaling alone. Intrinsic ill-conditioning and interval dependency can still make verification inconclusive.

`EigenDecompositionDiagnostics` exposes `strategy` (such as `ANALYTIC`, `TRIANGULAR`, `BLOCK_DIAGONAL`, `BLOCK_TRIANGULAR`, `JACOBI`, `SHIFTED_QR`, `COMPLEX_SCHUR`, `GERSHGORIN`, `SIMILARITY`, `KRAWCZYK`, `COMPLEX_KRAWCZYK`, `COMPLEX_QUADRATIC`, `COMPLEX_SQUAREFREE`, `REAL_SQUAREFREE`, or `COMPLEX_BLOCK_DIAGONAL`), `candidate_time`, and `verification_time`. Timings are optional and exclude some dispatch and bookkeeping. They are performance observations, not proof data. The optional diagnostics also record completed dispatch attempts in completion order, including failures before a strategy can establish a candidate: Jacobi, shifted QR, Gershgorin, similarity and real Krawczyk; the inclusive real solver; the approximate Schur probe/extraction and approximate square-free recovery; and the validated complex Krawczyk, quadratic, square-free and independent-block fallbacks. Each entry identifies the stage and outcome, elapsed wall time and increments of the candidate and verification counters. The real-path entry contains the dense real subattempts, so do not sum it with them. Recursive block work contributes to its parent timing; its child traces are not copied into the parent. Structural attempts within the real solver are included in real-path time rather than individually traced. Within a single dense validated real attempt, Similarity and Krawczyk share lazy numerical result slots for the actual midpoint and its symmetrized midpoint. Cache successful and inconclusive results alike, retain the original fallback order, and keep each interval certificate independent on the original input. The direct real-path diagnostic counters report actual midpoint solves, symmetrized solves and cache hits; nested block counters are not accumulated. The actual-midpoint numerical result and any Schur factors moved on its real-basis failure also survive until the complex Krawczyk seed attempt. An all-real Schur partition excludes complex seed extraction under the existing numerical dispatch rule; a nonreal partition supplies the same complex extraction without repeating real diagonalization or QR. A cached real success is not a complex candidate. When no actual-midpoint result exists, retain the original numerical dispatch; when no factors were captured on failure, retain the on-demand Schur probe. Two direct diagnostic counters distinguish midpoint-result and Schur-factor reuse. No proof is inferred from cached numerical factors. No cache survives the call or crosses input matrices or precision. No trace storage is allocated and no new clocks are read when diagnostics are absent. The benchmark program exercises complete decompositions with real and nonreal workloads at double and multiple precision; it is auxiliary and independent of solver correctness.

## Invariant subspace certification: `invariant_subspace.hpp`

An invariant subspace asks for a full-column-rank real matrix `U` and restriction `B` satisfying `A U = U B`. This condition makes sense without a complete eigenbasis or separate eigenvalues. Exact/validated statements must always refer to the **original interval family**, not to the result of a floating Schur reduction.

### Fixed coordinate subspaces

`certified_coordinate_invariant_subspace(A, coordinates, precision)` uses columns of the identity indexed by the nonempty, distinct coordinate set `S`. Writing `U` for those columns, invariance is equivalent to

~~~text
A[S_complement, S] = 0
B(A) = A[S, S]
A U = U B(A)
~~~

Every cross-block input coefficient must be precisely the singleton interval `[0,0]`. An interval merely including zero is not sufficient. On success, `CertifiedCoordinateInvariantSubspaceData<PR>` contains the fixed coordinate `basis`, interval `restriction`, and the coordinate ordering. It can certify noncontiguous coordinates, repeated spectra, defective restrictions, and conjugate-pair real invariant planes. No Schur transform or eigenpair separation is needed.

### Fixed (noncoordinate) graph

For `0 < k < n` partition the original matrix and choose a graph `X` of size `(n-k) x k`:

~~~text
A = [ A11  A12 ]       U = [ I_k ]
    [ A21  A22 ]           [  X  ]

B(A) = A11 + A12 X
F_A(X) = A21 + A22 X - X (A11 + A12 X)
~~~

Then `A U = U B(A)` if and only if `F_A(X) = 0`.

`certified_invariant_graph(A, graph, precision)` accepts a **fixed singleton-valued** graph and evaluates `F_A(X)` on the original interval matrix. Success requires each residual entry to evaluate to the exact singleton zero. The result `CertifiedInvariantGraphData<PR>` provides the fixed full-rank graph basis, the singleton graph, and enclosures for `B(A)` across the family. It is conservative: interval dependency can obscure an actual exact identity. It neither discovers a graph nor certifies an arbitrary interval family of candidate graph values.

### Locally unique graph for every matrix in a family

`certified_invariant_graph_near(A, graph_center, graph_box, preconditioner, precision)` replaces the fixed-graph requirement by an **existential, family-uniform** statement.

The unknown graph `X` is vectorized in row-major order. The caller provides a singleton center, a finite graph box containing that center strictly in its interior, and an interval preconditioner for the Riccati Jacobian. Using the original interval family, the routine encloses `F_A(X0)` and `D_X F_A` throughout the candidate box, then applies the shared Krawczyk certificate.

On success, for **each** represented point matrix `A_real` there exists a locally unique real graph `X(A_real)` inside the certified box. These graphs can differ between family members. `CertifiedInvariantGraphEnclosureData<PR>` contains `graph_enclosure`, `basis_enclosure` for `[I; X(A_real)]`, and `restriction_enclosure` for `A11 + A12 X(A_real)`. Their interval entries are correlated enclosures, not arbitrary independently chosen factors.

This statement establishes local invariant-graph existence and uniqueness within the specified box. It does not by itself establish isolated eigenvalue multiplicities, global uniqueness of the invariant subspace, a complete eigenbasis, or a certified spectral-cluster count.

### Certified spectral subspaces

The explicit `certified_spectral_subspace_from_schur(A, selected_blocks, center, radius, precision)` operation first obtains a uniformly certified graph G of dimension k on the original family. Under the invertible real similarity S=[I,0;G,I], the exact transformed matrix is block upper triangular with diagonal blocks R=A11+A12 G and D=A22-G A12. The routine encloses D using the correlated graph enclosure and obtains validated Spectrum results for R and D separately. A positive singleton radius and real singleton center define a conjugation-closed disk. Every rectangle of R must lie strictly inside, and every rectangle of D strictly outside, by outward interval bounds on squared distances. Thus the spectrum of the restriction consists of exactly all roots inside the disk (with algebraic multiplicities), and the certified graph spans the entire associated generalized spectral subspace for every family member. No diagonalizability hypothesis is needed. The quotient is not a complementary invariant basis. Failures are inconclusive. The selected Schur block indices are candidate data only, not a proof of spectral separation.

The spectral operation selects a coordinate chart by complete-pivot elimination on the selected midpoint Schur basis, keeping original row order within the chosen and remaining coordinates. It does not recompute the Schur block indices on a permuted matrix. If p is the returned `coordinate_order`, the interval proof is performed on B[i,j]=A[p[i],p[j]], an exact permutation of the original interval family. The graph and restriction are expressed in chart coordinates; `basis_enclosure` restores original coordinates by assigning row i of [I;G] to row p[i]. The quotient uses the same permutation. Numerical pivoting is only a heuristic; both the original-family Krawczyk and strict spectral separation gates are unchanged. No exhaustive search of all possible charts is claimed. After the local Krawczyk proof, if its certified box contains the zero graph, the spectral path also attempts the existing exact fixed-graph certificate on the permuted family. Only an identically zero interval residual permits replacing the graph enclosure by the singleton zero graph and its corresponding exact-coordinate basis and restriction. Local uniqueness ensures this is the same graph as the previously certified root. This avoids artificial perturbations of defective restrictions through A12 times a nonzero-width graph enclosure. The standalone fixed-chart graph interfaces retain their existing box semantics.

Python exposes the same operation for DP/MP bounds with typed data and optional return, including `coordinate_order`, `graph_enclosure` in chart coordinates and `basis_enclosure` in original coordinates.

### Certified complementary spectral subspaces

The explicit `certified_spectral_decomposition_from_schur(A, selected_blocks, center, radius, precision)` operation preserves the subspace-only API. In the selected chart, the exact triangular similarity has blocks [R,C;0,D], with C=A12. The outside invariant space of this transformed matrix is the graph [H;I] satisfying R H - H D = -C. Disjoint spectra imply a unique exact H for every coherent pair R,D, including defective blocks. The row-major linear operator has entries L[(i,j),(a,b)] = delta(j,b) R[i,a] - delta(i,a) D[b,j]. The routine encloses its coefficients and right-hand side, proposes a midpoint inverse and center, and verifies strict Krawczyk inclusion and contraction. The norm-based box radius is candidate data only. Independent overestimation of R,D may prevent verification; failure is inconclusive.

In chart coordinates the combined basis is T=[I,H;G,I+G H], with exact inverse T^{-1}=[I+H G,-H;-G,I]. Thus T^{-1} B T=diag(R,D) for the permuted input B. If P is the coordinate permutation with P e_i=e_{p[i]}, the returned combined basis encloses P T, and the inverse encloses T^{-1} P^T. No independent interval inversion of the assembled basis is required. The outside basis consists of the last n-k columns of P T and spans the full outside generalized spectral subspace. All enclosures refer to coherent point factors for each A; arbitrary interval entries need not satisfy the exact identities. The returned subspace retains both root lists and both restriction blocks (R and D); D also acts as the outside restriction.

The typed DP/MP Python operation returns the same subspace, Sylvester enclosure, complementary basis, combined basis and inverse basis, or None on inconclusive certification. This is a two-block decomposition, not an arbitrary multi-cluster or complete eigenvector decomposition.

### Certified multicluster spectral decomposition

The operation `certified_spectral_clusters_from_schur(A, disks, precision)` accepts an ordered nonempty list of (center,radius) pairs of finite singleton bounds. Radii must be positive, and the real-centered disks strictly disjoint by outward interval comparison. Each disk must contain at least one root and their union must cover the entire spectrum. The result contains restriction matrices and root lists (with multiplicity) in disk order, together with the combined basis and its inverse.

For each disk except the last, compute midpoint Schur on the remaining quotient and classify complete blocks using `blocks_in_real_disk`. These indices are candidate data only. The existing two-block spectral and Sylvester certificates prove the split for the whole interval quotient. If the already extracted dimension is k and Q is the next coherent two-block basis, compose the combined basis on the right with diag(I_k,Q) and its inverse on the left with diag(I_k,Q^{-1}). All products are outward interval enclosures; for each original A the coherent factors are retained by induction even though independent interval evaluation loses correlations. Recurse on the certified quotient, not on a newly computed interval similarity of A. The final validated Spectrum must have every root rectangle strictly inside the final disk. The one-disk case uses the identity similarity. Failure at any stage is inconclusive; in particular independent interval quotient overestimation may prevent further splits. No eigenvector completeness or simplicity is assumed. The typed DP/MP Python binding accepts the same list of pairs.

### Schur-generated graph candidates

The three standalone graph interfaces below use the original first `k` coordinates; the spectral operation above selects its chart automatically. Given a Schur-selected orthonormal basis `Q1` for a `k`-dimensional real invariant subspace, partition its rows as `Q1 = [R; S]`. When `R` is invertible, the same subspace is represented by `X = S R^{-1}`.

Three interfaces expose this separation between discovery and proof:

1. `approximate_invariant_graph_from_schur(A, selected_blocks, precision)` forms the approximate Schur candidate, including complete real conjugate-pair blocks, and checks the chart inversion, finite values, graph scale, and original-matrix Riccati residual. It supplies **no** interval certificate.
2. `certified_invariant_graph_from_schur(A, selected_blocks, graph_box, preconditioner, precision)` uses the interval family's midpoint to generate a singleton numerical graph candidate, but verifies the supplied box and preconditioner against the **original family** with `certified_invariant_graph_near`.
3. `certified_invariant_graph_from_schur(A, selected_blocks, precision)` also proposes a preconditioner from the midpoint Riccati Jacobian and chooses precision- and correction-scaled candidate boxes, with a bounded sequence of enlargements. Every accepted result passes the same rigorous original-family Krawczyk gate.

The graph chart can be singular or nearly vertical; nearby Schur blocks may resist reordering; the interval Jacobian may fail contraction. These are inconclusive outcomes rather than permission to weaken the inclusion test. The methods are real even when a selected Schur block represents a conjugate pair.

## Shared interval root-contracting primitives: `validated_root_contractors.hpp`

This header provides reusable, noniterative numerical building blocks for square vector equations; it does not evaluate a user-defined function or depend on a general equation solver.

- `interval_newton_image(center, residual_at_center, jacobian)` computes `x0 - J(X)^{-1} f(x0)` using interval matrix inversion. The caller must supply a Jacobian enclosure valid throughout the intended box and ensure the inverse can be established. The returned image alone proves neither existence nor uniqueness.
- `krawczyk_image(center, residual_at_center, jacobian, box, preconditioner)` computes
  `K(X) = x0 - C f(x0) + (I - C J(X)) (X - x0)`.
  The supplied `C` is a preconditioner, usually an approximate inverse; it need not itself be a validated inverse to calculate the image.
- `krawczyk_certifies_unique_root(center, residual_at_center, jacobian, box, preconditioner)` is the validated proof gate. Under the caller's continuously differentiable-function and interval-enclosure assumptions, it requires a singleton finite center strictly inside a finite convex box, finite defect entries, strict infinity-norm contraction `||I-CJ(X)||_infinity < 1`, and **strict** componentwise inclusion `K(X) subset interior(X)`. It returns `true` only when those sufficient conditions establish a unique root in the box. `false` is inconclusive.

All vector and matrix dimensions must agree, and the matrix arguments are square. The proof checks are performed using outward-rounded interval arithmetic. Binary64 arithmetic can yield nonfinite image endpoints through finite-input overflow, whereas the native multiple-precision implementation checks exponent overflow and can raise an exception. These numerical backend differences do not relax any mathematical certification condition.

The same primitive underlies verified individual eigenpair equations and locally unique graph Riccati equations, rather than duplicating a general-purpose root solver inside each spectral algorithm.

## Architecture, safety boundaries, and limitations

### Layer separation

- **Numerical primitives:** real and complex arithmetic, matrices, verified interval inverses, and the root image/certificate functions.
- **Real Schur backend:** reusable approximate orthogonal reduction and coherent real block information, independently of eigenvectors.
- **Spectrum:** complete algebraic-multiplicity eigenvalue multiset using structural blocks first, Schur for numerical dense candidates, and independent polynomial root-count certificates for validated dense simple roots and clusters.
- **Unified eigendecomposition:** real-first complete-basis solver; complex fallback shares the real Schur backend and is invoked only when necessary.
- **Invariant-subspace layer:** Schur selection produces approximate real spaces; direct structural and Riccati/Krawczyk methods establish interval-family proofs.

No API should infer the existence of an eigenbasis merely from a complete spectrum. No floating result should be relabeled validated. Invariant-graph certificates concern the original interval family; midpoint and Schur calculations are only candidate generators.

### Current scope limits

- No general validated dense real Schur decomposition, no general certification of repeated eigenbases for interval families with varying repeated roots, and no guarantee that every dense root cluster can be isolated by the bounded monomial-dominance search.
- No complete general-purpose eigendecomposition for every diagonalizable matrix: repeated, clustered, defective, poorly conditioned, or nonfinite cases can be inconclusive.
- No general spectral projector or contour-integral root count. The certified spectral graph method establishes full disk-selected subspaces with automatic chart selection. The complementary spectral decomposition additionally encloses a two-block diagonalization; ordered disjoint real-centered disks can specify a complete multicluster partition. More general cluster regions are not supported.
- Graph certificates are local and chart-dependent. A successful family certificate can describe different graphs for different members of the interval family; it does not imply a single fixed subspace.
- The C++ spectral templates are exposed in Python for double and multiple precision, both approximate and validated, through the typed `*Spectrum` and `*EigenDecomposition` classes. Python exposes statuses, optional result data and both real/complex factor types. The same complex result representation supports interval-valued certified eigenpairs.
- The implementation is independent of PDE assumptions and contains no specialized integration with downstream evolution algorithms.

## Mathematical references

- A. S. Householder, “Unitary Triangularization of a Nonsymmetric Matrix,” *Journal of the ACM* 5(4), 339–342 (1958): orthogonal reflection methods.
- J. G. F. Francis, “The QR Transformation,” Parts I and II, *The Computer Journal* 4 (1961–1962): implicit shifted QR.
- J. H. Wilkinson, *The Algebraic Eigenvalue Problem*, Clarendon Press (1965): real Schur form, symmetric methods, eigenvectors, and numerical stability.
- S. Warshall, “A Theorem on Boolean Matrices,” *Journal of the ACM* 9(1), 11–12 (1962): reachability and structural decomposition.
- S. Gerschgorin, “Ueber die Abgrenzung der Eigenwerte einer Matrix,” *Bulletin de l'Académie des Sciences de l'URSS* (1931): eigenvalue localization.
- Z. Bai and J. Demmel, “On Swapping Diagonal Blocks in Real Schur Form,” LAPACK Working Note 54 (1993): real Schur reordering.
- G. W. Stewart and J.-G. Sun, *Matrix Perturbation Theory*, Academic Press (1990): invariant subspaces and graph/Riccati coordinates.
- R. Krawczyk, “Newton-Algorithmen zur Bestimmung von Nullstellen mit Fehlerschranken,” *Computing* 4, 187–201 (1969): rigorous interval root inclusion.



## 2026-12-02 — Downstream header compatibility

Integration benchmarks expose namespace shadowing under Clang -Wshadow -Werror: the Schur reorder parameter `order` conflicts with the integration attribute generator and the spectrum loop variable `size` conflicts with the utility attribute generator. Rename them to `block_order` and `block_size`, respectively, including the Doxygen parameter name. No changes to algorithms, public types or warning settings. Downstream CI must be rerun after propagating the dependency pins.
