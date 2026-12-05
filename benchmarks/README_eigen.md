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

Retain both CSV files for comparison.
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


The final driver has no internal profiling or dispatch instrumentation; the
ordinary CSV columns and optional width columns remain unchanged.
