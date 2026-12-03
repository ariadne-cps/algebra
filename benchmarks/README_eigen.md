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
    python3 benchmarks/compare_eigen_benchmarks.py main.csv eigen.csv > comparison.csv

Repeat both commands with --profile and different output filenames to
compare the diagnostic strategies and candidate/verification costs. Do not
mix profiled and unprofiled timings. The script checks exact configuration
matching, reports speedup (baseline median / candidate median) only for
two successful outcomes, and exits nonzero for a success-to-inconclusive
regression. A speedup greater than one is an improvement. The raw CSVs
retain median absolute deviations and other sample statistics. Run on an
otherwise idle machine; repeat in reversed order to check thermal drift.

The four additional workloads exercise dense repeated real roots,
dense repeated mixed roots, a fixed-spectrum interval family and
varying independent interval blocks. Approximate repeated-root cases
may be inconclusive. The default configuration count is 99.

The comparison script does not check that the caller used identical
iteration counts, warm-ups, compiler options or hardware: record those
alongside the data. A successful timing is not itself a numerical proof;
the functional regression suite remains the correctness gate.
