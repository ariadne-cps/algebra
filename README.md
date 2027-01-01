# Ariadne Algebra

[![Format](https://github.com/ariadne-cps/algebra/actions/workflows/format.yml/badge.svg)](https://github.com/ariadne-cps/algebra/actions/workflows/format.yml)
[![macOS Status](https://github.com/ariadne-cps/algebra/actions/workflows/macos.yml/badge.svg)](https://github.com/ariadne-cps/algebra/actions/workflows/macos.yml)
[![Ubuntu Status](https://github.com/ariadne-cps/algebra/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/ariadne-cps/algebra/actions/workflows/ubuntu.yml)
[![Windows Status](https://github.com/ariadne-cps/algebra/actions/workflows/win.yml/badge.svg)](https://github.com/ariadne-cps/algebra/actions/workflows/win.yml)
[![Sanitizers Status](https://github.com/ariadne-cps/algebra/actions/workflows/sanitizers.yml/badge.svg)](https://github.com/ariadne-cps/algebra/actions/workflows/sanitizers.yml)
[![Coverage Status](https://github.com/ariadne-cps/algebra/actions/workflows/coverage.yml/badge.svg)](https://github.com/ariadne-cps/algebra/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/ariadne-cps/algebra/branch/main/graph/badge.svg)](https://codecov.io/gh/ariadne-cps/algebra)

Ariadne Algebra is a standalone C++20 layer for linear algebra, polynomial
representations, differential algebra and matrix functions over Ariadne
numeric types. It is also part of the
[Ariadne repository structure](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md).

## Features

- Matrices, vectors, decompositions and linear-system operations.
- Sparse expansions, power series, power-basis, Chebyshev and Bernstein polynomials.
- Differential-algebra types and graded structures.
- Approximate and validated real matrix exponential and matrix phi functions.
- Spectral analysis through `Spectrum`, `SchurDecomposition` and `EigenDecomposition`.
- Interval eigenpair certification and invariant-subspace certificates for coordinate spaces and invariant graphs, including local Krawczyk verification.

## Dependencies

- A C++20 compiler, CMake and Git are required.
- [Ariadne Interval](https://github.com/ariadne-cps/interval) supplies the direct production dependency and brings Numeric, Foundation and Utility transitively.
- [Ariadne Build](https://github.com/ariadne-cps/build) supplies shared CMake infrastructure.
- [Ariadne Testing](https://github.com/ariadne-cps/testing) and [Ariadne Benchmarking](https://github.com/ariadne-cps/benchmarking) are standalone development dependencies, not production library dependencies.
- Python 3.11 or later with development headers is required for optional Python bindings.
- Doxygen is optional for generating API documentation; Python 3, BibTeX and Perl are required for citations.

## Build

```bash
git clone https://github.com/ariadne-cps/algebra.git
cd algebra
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release --parallel --target ariadne-algebra bindings
cmake --install build-release --prefix install
```

For C++ only, set `-DBUILD_PYTHON_BINDINGS=OFF` and omit the `bindings`
target. CMake initializes the pinned dependencies needed for the selected
targets; recursive submodule cloning is unnecessary.

Use `ariadne-algebra.hpp` in C++ or import `pyariadne_algebra` with the
optional standalone Python bindings. See the [tutorial guide](tutorial/README)
and [development guide](doc/development.md) for tests and manual benchmarks.

Generate hierarchical documentation with:

```bash
cmake -S . -B build-docs -DBUILD_PYTHON_BINDINGS=OFF -DDOXYFILE_LATEX=OFF
cmake --build build-docs --target doc-html
```

Open `build-docs/docs/html/index.html` and select **Manuals** for the Algebra,
Numeric and Foundation background chapters. The recovered historical chapters
are not current API specifications and contain material pending mathematical
review.

## Scientific methods and attribution

Scientific references are recorded at relevant implementation sites and in
the module bibliography, distinguishing classical methods and identities
from Ariadne-specific arithmetic, certification and implementation policies.
See also the design documents for [polynomial representations](doc/chebyshev_bernstein_polynomial_design.md),
[eigendecomposition](doc/eigen_decomposition_design.md),
[matrix functions](doc/matrix_functions_design.md),
[sweeping](doc/sweeping_policy_design.md) and
[vector and covector semantics](doc/vector_covector_design.md).

## Contribution guidelines

Report issues and propose changes through the
[Algebra repository](https://github.com/ariadne-cps/algebra).
