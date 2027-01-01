# Algebra development

## Tests

```bash
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug -DWARNINGS_AS_ERRORS=ON
cmake --build build-debug --parallel --target tests
ctest --test-dir build-debug --output-on-failure
```

For Python tests, enable the optional bindings with Python 3.11 or later
and use the standalone CMake test configuration.

## Eigenvalue benchmark

An optional benchmark measures complete `EigenDecomposition<P,PR>` calls
in double and multiple precision, including validated certification outcomes.

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DBUILD_PYTHON_BINDINGS=OFF
cmake --build build-release --parallel --target benchmarks
./build-release/benchmarks/benchmark_eigen_decomposition --sizes 3,8,16 --bits 53,128 --iterations 3 --samples 7 --warmups 1
```

Use `--csv` for machine-readable results and `--profile` for algorithm and
verification timings. CI builds the benchmark but does not execute it.
See `benchmarks/benchmark_eigen_decomposition.cpp` for workloads and options.
