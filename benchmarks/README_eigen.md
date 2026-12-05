# Comparing eigen decomposition benchmarks

Use the identical benchmark driver, compiler, Release configuration, dependency
pins, machine and CLI settings for both revisions. The comparison mode records
inconclusive outcomes without treating a quick failure as a speedup. Ordinary
mode still requires success for validated repeated-root workloads.

From the root of the eigen checkout, after pulling the updated driver:

    git worktree add --detach ../algebra-baseline 284f18a52c7edfaa6364ab255110a30179e0243d
    cp benchmarks/benchmark_eigen_decomposition.cpp ../algebra-baseline/benchmarks/
    cmake -S . -B build-benchmark -DCMAKE_BUILD_TYPE=Release -DBUILD_PYTHON_BINDINGS=OFF
    cmake -S ../algebra-baseline -B ../algebra-baseline/build-benchmark -DCMAKE_BUILD_TYPE=Release -DBUILD_PYTHON_BINDINGS=OFF
    cmake --build build-benchmark --target benchmark_eigen_decomposition --parallel
    cmake --build ../algebra-baseline/build-benchmark --target benchmark_eigen_decomposition --parallel

The baseline worktree is detached and the copied driver is an uncommitted
change there; neither main nor its library implementation is modified.
Use the same compiler explicitly if the CMake defaults differ.

    ./build-benchmark/benchmarks/benchmark_eigen_decomposition --comparison --csv --warmups 3 --iterations 5 --samples 11 > eigen.csv
    ../algebra-baseline/build-benchmark/benchmarks/benchmark_eigen_decomposition --comparison --csv --warmups 3 --iterations 5 --samples 11 > main.csv

Repeat both commands with --profile and different output filenames to
compare the diagnostic strategies and candidate/verification costs. Do not
mix profiled and unprofiled timings. Retain both CSV files for comparison.
Match configurations by backend, workload, matrix order and precision;
compute speedup (baseline median / candidate median) only for two successful
outcomes. A success-to-inconclusive change is a regression, not a speedup.
A speedup greater than one is an improvement; 20% reduction in median time
corresponds to a speedup of 1.25. The raw CSVs retain median absolute
deviations and other sample statistics. Run on an otherwise idle machine;
repeat in reversed order to check thermal drift.

The four additional workloads exercise dense repeated real roots,
dense repeated mixed roots, a fixed-spectrum interval family and
varying independent interval blocks. Approximate repeated-root cases
may be inconclusive. The default configuration count is 99.

Use the C++ benchmark executable only. Record identical iteration counts,
warm-ups, compiler options and hardware alongside the data. A successful timing is not itself a numerical proof;
the functional regression suite remains the correctness gate.

## Enclosure quality

Add `--widths` to the same C++ driver to report the maximum and sum of
validated eigenvector entry widths from the untimed pilot result.
For real factors these are the original metrics. For complex factors
each real and imaginary component contributes its own interval width:
the maximum is over all component widths and the sum includes both
components. The additional max/sum complex value and inverse widths
use the same convention for eigenvalues and inverse eigenvectors.
Widths are computed from directed interval endpoints before conversion
to double for reporting. Approximate and inconclusive outcomes leave
width fields empty; real factors leave the complex-only fields empty.
This option works with `--csv` and does not change the timed operation.
Use the identical driver on the comparison revision to compare widths;
these are numerical quality metrics, not mathematical proof gates.

## Similarity verification profiling

With `--profile` (or `--attempts`) the current implementation also
reports four Similarity subtimers: construction and validated inversion
of the point basis, the two interval transformation products, Gershgorin
on the transformed family, and lifting the eigenvectors. They accumulate
all entered phases, including unsuccessful attempts, and exclude
warm-ups. CSV fields contain medians of per-call round averages;
older comparison revisions without these counters leave the fields
empty. These times are included in verification time, not additional
costs. Individual medians need not sum to the aggregate median.
Use unprofiled measurements for speedup comparisons.

## Dispatch-level profiling

On the eigen implementation, add --attempts to collect a second table of
completed dispatch stages (this implies --profile):

    ./build-benchmark/benchmarks/benchmark_eigen_decomposition --warmups 3 --attempts --summary median,mad,min,max

Elapsed, candidate and verification times are medians of per-call round
averages, excluding warm-ups. The real_path row includes Jacobi, shifted QR,
Gershgorin, similarity and real Krawczyk subattempts; do not add it to their
rows. Structural and recursive block work is included in parent durations
rather than separately enumerated. The stage name identifies an attempted
algorithm even if it fails before assigning the final strategy. A Schur probe
without a nonreal block is inconclusive, and may precede successful approximate
square-free recovery.

With --csv --attempts, an additional attempt_trace field encodes completion-order
records separated by semicolons, each as stage:outcome:elapsed_ns:candidate_ns:verification_ns.
The baseline implementation may not expose traces; the common driver then
leaves this field empty. This mode adds instrumentation and reporting overhead:
use unprofiled measurements for speedup comparisons.
