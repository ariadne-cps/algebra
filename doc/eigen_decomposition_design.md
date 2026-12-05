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
| Full eigenvector basis | `EigenDecomposition<P,PR>` | Real or complex basis, selected by result variant | Real and complex eigenpair certificates, exact annihilating-polynomial bases, and independent-block assembly |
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

`EigenDecomposition<P,PR>(precision)(A)` computes a full basis without requiring the caller to choose in advance between real and complex coefficients.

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

### Repeated eigenvalues and independent blocks

**Exact square-free annihilation.** A complete basis with repeated eigenvalues requires a semisimplicity proof, not merely a root-count certificate. For a point matrix, compute the characteristic polynomial with exact rational arithmetic and divide it by its gcd with its derivative to obtain the monic square-free polynomial p. Verify p(A)=0 exactly. Since p has only simple roots, annihilation implies semisimplicity over C; a defective matrix with the same characteristic polynomial cannot pass this identity.

For an interval box, propose p from the exact lower-endpoint matrix A0. Represent each nonsingleton coefficient by an independent formal variable in A=A0+sum_j x_j E_j. Evaluate p(A) by sparse multivariate rational Horner expansion. Every coefficient matrix, including those of mixed monomials, must vanish exactly. This establishes a common annihilator for the entire independent-entry family; checking endpoints or individual coordinate slices would not suffice. The symbolic path bounds storage to 256 monomials and 65536 rational coefficients; resource exhaustion is inconclusive.

Enclose the roots of p by applying Spectrum to its companion matrix and require pairwise disjoint root rectangles before constructing the basis. For each root lambda, synthetic division and Horner evaluation enclose columns of (p(t)/(t-lambda))(A). The identity (A-lambda I)q(A)=p(A)=0 puts these columns in the corresponding eigenspace. Numerical pivoting proposes n independent columns across the eigenspaces; verified inversion of the selected real or realified complex basis establishes independence for every represented matrix. The number of independent columns assigned to each root gives its multiplicity. For all-real spectra, retain the real result and ascending ordering. Neither numerical rank nor approximate coincidence of roots is a proof.

Extreme global magnitudes are handled only after proving the exact original annihilation identity: for a positive singleton scale s, use B=A/s and the exact polynomial p_s(t)=p(s*t)/s^degree, then rescale the eigenvalues, not the eigenvectors. Normalizing candidate columns by exact positive singleton scales can avoid overflow and improve conditioning; columns whose enclosure contains the zero vector are excluded from that normalized attempt. The final inverse certificate applies to the actual scaled basis. If the normalized attempt fails, the unscaled selection remains available. Moderate matrix scales use the original unscaled polynomial.

**Approximate repeated real roots.** When the ordinary real numerical path cannot construct a full basis, the public approximate solver can lift the stored floating entries to exact singleton intervals, use the square-free certificate, and round the resulting real factors. Original-matrix scale-relative residual and inverse checks are still required; rounding discards the interval proof. This recovery is deliberately disabled in the approximate dispatch used solely to generate complex seeds, since its real result cannot help that consumer.

**Independent coordinate blocks.** A direct-sum certificate requires provably zero cross-block entries in both directions. The original matrix need not already be in contiguous block order. Each smaller block is certified recursively, then the coherent local bases and their inverses are assembled in original coordinates. Mixed or complex results need no cross-block root separation; real results retain ascending order through a certified merge, which can be inconclusive for overlapping interval root labels. A failed local certificate, or cross-block coefficients that merely contain zero, cannot establish a global direct sum.

After an inconclusive validated real attempt, a known independent partition is tried before the global simple complex, quadratic and square-free certificates. Cached partitions must still be checked against the original family for coverage and exact-zero coupling. If local certification fails, the global proof attempts retain their relative order. If structure was not inspected, a late independent-block attempt remains available. A known connected graph is not inspected again.

### Performance boundary

The public solver does not collect timing, strategy or dispatch traces.
The separate C++ benchmark measures end-to-end execution and enclosure
widths. Within a dense validated real attempt, Similarity and Krawczyk
share numerical result slots for the actual midpoint and its symmetrized
midpoint, including inconclusive results. The actual midpoint result and
any Schur factors captured on real-basis failure survive until the complex
Krawczyk seed attempt. A cached real success is not a complex candidate;
all-real Schur partitions exclude complex extraction. Missing cached
factors retain the original on-demand Schur probe. No cache crosses
inputs or working precisions, and no numerical seed constitutes proof
data. Structural, numerical and certification fallback order is unchanged.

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

An exactly zero graph should not be widened artificially when that would perturb a defective restriction. The spectral path may preserve the singleton zero graph only if it lies in the certified graph box and the fixed-graph verifier proves exact invariance for the entire permuted original family.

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
- The C++ spectral templates are exposed in Python for double and multiple precision, both approximate and validated, through the typed `*Spectrum`, `*EigenDecomposition` and `*SchurDecomposition` classes. Python exposes statuses, optional result data and both real/complex factor types. The same complex result representation supports interval-valued certified eigenpairs. Schur exposes block reordering, leading and selected invariant spaces and real-disk selection; validated Schur remains inconclusive. The public coordinate, fixed-graph, local graph and Schur-seeded graph APIs and all three spectral partition operations are exposed at DP and MP, including both supplied-box and automatic graph overloads. Python returns None for absent certificates. The nested spectral-subspace `graph` is the chart-coordinate certificate; the existing flattened fields and the original-coordinate basis remain available.
- The implementation is independent of PDE assumptions and contains no specialized integration with downstream evolution algorithms.

## Alternatives and design trade-offs

| Alternative | Decision and rationale |
| --- | --- |
| Derive the spectrum from a full eigenbasis | Rejected as the general architecture: defective matrices still have complete spectra. Independent polynomial root counts also avoid a Spectrum/EigenDecomposition dependency cycle. |
| Treat midpoint Schur factors or small residuals as validation | Rejected: they are numerical candidates only; all rigorous certificates refer to the original interval family. |
| Infer exact repeated eigenvalues from numerical root grouping or numerical nullity | Rejected for validation. Use exact annihilation, certified independent blocks or rigorous root counts, depending on the requested result. |
| Verify a common polynomial by endpoint or coordinate-slice sampling | Rejected: mixed terms can invalidate the identity on the joint interval box. |
| Use a fixed graph chart for every spectral subspace | Insufficient for vertical or ill-conditioned spaces. Spectral operations select the chart from the approximate basis and prove the graph on the permuted original family; standalone fixed-chart APIs remain useful. |
| Use the graph enclosure as the sole proof of a spectral split | Rejected: dimension and invariance alone do not prove which roots lie inside a disk. Spectral separation of the restriction and quotient is additionally required; complementary decomposition also needs a verified Sylvester solve. |
| Always form the full complex eigenproblem | Rejected as the default. Real arithmetic and reusable Schur blocks avoid unnecessary complex allocation and computation; the complex engine is internal. |
| Always use interval Gaussian elimination for strongly dominant eigenvector systems | Retained as the general fallback; the bounded Neumann expansion provides a cheaper sufficient certificate without relaxing the basis gate. |
| Keep two buffers for the polynomial shift or recompute every unchanged seed group | Superseded by the equivalent descending-index in-place shift and per-group cache. Radius limits and strict root counts are always recomputed. |
| Compute a separate certificate for both members of a conjugate pair | Kept as a fallback. Real input and a certified nonreal normalized eigenpair justify conjugating its enclosure when the candidate match is unambiguous. |
| Expose solver profiling and strategy tracing in the public API | Not part of the mathematical contract; the solver returns statuses and factors. End-to-end timing and width diagnostics belong in the separate C++ benchmarks. |

The precision, dimension, conditioning and search cutoffs are conservative algorithmic policies, not mathematical existence criteria. An optimization must preserve the original proof gates and fall back when its stronger sufficient conditions are not met. The regression suites in `tests/` and `python/tests/` exercise analytic references, defective controls, interval-family inclusion and rejected proof conditions; [benchmarks/README_eigen.md](../benchmarks/README_eigen.md) describes numerical performance comparisons. Benchmark timings and CI results are not part of this design contract.

## Mathematical references

- A. S. Householder, “Unitary Triangularization of a Nonsymmetric Matrix,” *Journal of the ACM* 5(4), 339–342 (1958): orthogonal reflection methods.
- J. G. F. Francis, “The QR Transformation,” Parts I and II, *The Computer Journal* 4 (1961–1962): implicit shifted QR.
- J. H. Wilkinson, *The Algebraic Eigenvalue Problem*, Clarendon Press (1965): real Schur form, symmetric methods, eigenvectors, and numerical stability.
- S. Warshall, “A Theorem on Boolean Matrices,” *Journal of the ACM* 9(1), 11–12 (1962): reachability and structural decomposition.
- S. Gerschgorin, “Ueber die Abgrenzung der Eigenwerte einer Matrix,” *Bulletin de l'Académie des Sciences de l'URSS* (1931): eigenvalue localization.
- Z. Bai and J. Demmel, “On Swapping Diagonal Blocks in Real Schur Form,” LAPACK Working Note 54 (1993): real Schur reordering.
- G. W. Stewart and J.-G. Sun, *Matrix Perturbation Theory*, Academic Press (1990): invariant subspaces and graph/Riccati coordinates.
- R. Krawczyk, “Newton-Algorithmen zur Bestimmung von Nullstellen mit Fehlerschranken,” *Computing* 4, 187–201 (1969): rigorous interval root inclusion.
