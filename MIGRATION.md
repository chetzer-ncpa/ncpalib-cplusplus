# `ncpalib-cplusplus` C++17 Refactor Migration Guide

This document summarizes the C++17 modernization, new unified APIs, behavioral fixes, and deprecated legacy interfaces across `ncpalib-cplusplus` (branches `full_refactor` and `refactor_linearalgebra`) to guide migrating downstream applications.

All refactored headers target **C++17** (`-std=c++17`) and compile cleanly with `-Wall -Wextra -Werror=deprecated-declarations`.

---

## 1. Build & Feature Detection (`NCPA/extern.hpp`)

Optional backends now use a uniform **three-flag** macro pattern:

| Flag | Meaning |
| :--- | :--- |
| `NCPA_HAVE_<LIB>` | Auto-detected via `__has_include` (`1` or `0`; overridable via `-D`). |
| `NCPA_USE_<LIB>` | User opt-in/opt-out (`1` by default; pass `-DNCPA_USE_GSL=0` or `-DNCPA_USE_LANL=0` to disable even if installed). |
| `NCPA_ENABLE_<LIB>` | Effective gate (`NCPA_HAVE_<LIB> && NCPA_USE_<LIB>`). Gate downstream code on `NCPA_ENABLE_*`. |

Currently defined for `GSL`, `GSL_STEFFEN`, and `LANL` (`NCPA_ENABLE_GSL`, `NCPA_ENABLE_GSL_STEFFEN`, `NCPA_ENABLE_LANL`).

---

## 2. Core & Utility Modules

### `NCPA/types.hpp` & `NCPA/constants.hpp`
- C++17 `_v` / `_t` traits (`NCPA::types::is_numeric_v<T>`, `is_complex_v<T>`, `is_std_vector_v<T>`, etc.).
- Constants use `inline constexpr` templates (`NCPA::constants::pi_v<T>`, `zero<T>()`, `one<T>()`).

### `NCPA/arrays.hpp`
- `NCPA::arrays::index_vector<T>(n)` is **deprecated** — replace with `std::iota`.
- `NCPA::arrays::ndvector` is **deprecated** — prefer `SmartArray` / `SmartVector` or standard containers.

### `NCPA/dsp.hpp`
- **Important behavioral fix**: `FFTW::compute(double*, std::complex<double>*, size_t, fft_sign_t, fft_scaling_t)` now **honors `fft_sign_t::POSITIVE`** (by conjugating the real-to-complex output before mirroring), making it consistent with `PocketFFT` and with `FFTW`'s complex-to-complex transform.
  - Previously, `FFTW`'s real-to-complex transform ignored `fft_sign_t::POSITIVE` and always returned the `NEGATIVE` ($e^{-i\omega t}$) sign. Check any downstream code that previously worked around the flipped sign!

### `NCPA/configuration.hpp`
- New `Configuration` / `Parameter` / `Configurable<Derived>` / `Argument` / `ArgumentSet` / `CommandLineParser` / `HelpFormatter` / `Validation` system with units support, aliases (both `args.add_alias("flag", "f")` and chained `args.add_flag("flag", ...).add_alias("f")`), negative-number handling, `--` positional separator, and typed validation.

---

## 3. Interpolation (`NCPA/interpolation.hpp`)

### Old vs. New API
| Deprecated Legacy API | Modern Replacement |
| :--- | :--- |
| `Interpolator1D<T, U>`, `Interpolator2D<T, U>`, `Interpolator3D<T, U>` | Unified `NCPA::interpolation::Interpolator<T>` |
| `Extrapolator1D<T, U>` | `interp.set_extrapolator(extrapolator_type)` on `Interpolator<T>` |
| `InterpolatorFactory<T, U>::build(interpolator_1d_type_t)` | `InterpolatorFactory<T>::build(interpolator_type_t)` |

### Key Fixes & Additions
- Ported LANL's `HybridSpline3D` (3D bicubic-in-x,y / linear-or-cubic-in-z).
- Fixed LANL `HybridSpline3D` `_dfdy_slopes` typo and `BicubicSpline2D` scaled finite-difference / cross-derivative bug.
- GSL 1D splines now validate minimum point counts before calling GSL (e.g., `GSL_STEFFEN` requires `>= 3` points, throwing `std::invalid_argument` instead of triggering `gsl_error` abort).

---

## 4. Atmosphere (`NCPA/atmosphere.hpp`)

### Old vs. New API
All legacy 1D/2D/3D classes (`Atmosphere1D`, `Atmosphere2D`, `Atmosphere3D`, `AtmosphericProperty1D/2D/3D`, `AtmosphereReader1D/2D`, `AtmosphereFactory`, etc.) are **deprecated** (retained in `NCPA/atmosphere.hpp` for backwards compatibility).

| Deprecated Legacy API | Modern Replacement |
| :--- | :--- |
| `Atmosphere1D` / `Atmosphere2D` / `Atmosphere3D` | Unified concrete `NCPA::atmos::Atmosphere` (1D, 2D, or 3D in arbitrary coordinate systems via numeric axis indices or string labels) |
| `AtmosphericProperty1D/2D/3D` | `NCPA::atmos::AtmosphericProperty` wrapping `ScalarProperty`, `GridProperty<N>`, `PiecewiseStratifiedProperty`, or any custom `AtmosphericPropertyBase` subclass (e.g., on-the-fly file/model evaluation) |
| `AtmosphereReader1D` / `AtmosphereReader2D` | `Configurable`-based `AtmosphereReader`, `NCPAPropReader1D`, `NCPAPropReader2D`, `AtmosphereReaderFactory` |

### Key Notes
- `Atmosphere` supports mixed-dimension properties (e.g., scalar + 1D + 2D + 3D properties inside one `Atmosphere`), unit conversion on properties and axes, and both `Interpolator`-style (`eval_f`, `eval_df`, `eval_ddf`) and `Atmosphere3D`-style (`get`, `get_first_derivative`, `get_second_derivative`) query methods.
- Fixed physics/formula bugs in `NCPA/atmosphere/calculations.hpp`.
- Experimental 3D `.ncpaprop` reader is intentionally omitted for now.

---

## 5. Linear Algebra (`NCPA/linearalgebra.hpp`)

### Removed Orphaned Headers
Removed 10 uncompilable/unused headers (views will be re-introduced later):
`diagonal_matrix.hpp`, `tridiagonal_matrix.hpp`, `sparse_matrix_compressed.hpp`, `sparse_matrix_coo.hpp`, `outrigger_matrix.hpp`, `matrix_view.hpp`, `transpose_view.hpp`, `matrix_orig.hpp`, `sparse_matrix.hpp.old`, `debug.hpp`.

### Vectors (`Vector`, `dense_vector`, `sparse_vector`)
- **`dot()` remains bilinear** ($\sum a_i b_i$) for backwards compatibility with existing physics/propagation codes.
- Added **`hermitian_dot()`** ($\sum \overline{a_i} b_i$), **`norm()`** ($\sqrt{\sum |a_i|^2}$), **`conjugate()`**, **`finalize()`** / **`is_finalized()`** (for future PETSc/distributed backends), and `Vector(const abstract_vector<T>&)` constructor.
- Fixed `sparse_vector` self-aliasing in `add(v, mod)`, `resize(0)`, `subvector()` offset, `splice()` zero overwriting, and zero-entry filtering.

### Matrices (`Matrix`, `dense_matrix`, `band_diagonal_matrix`, `symmetric_matrix`)
- Added **`conjugate()`**, **`adjoint()`**, **`is_hermitian()`**, **`is_block_matrix()`**, and **`finalize()`** / **`is_finalized()`**.
- **`symmetric_matrix::multiply()`** now returns `band_diagonal_matrix` (or `dense_matrix` for non-band RHS) because the product of two symmetric matrices is not generally symmetric unless they commute.
- **`Matrix::determinant()`** now checks `is_square()`, uses pivoted LU with exact permutation sign $\det(P)$, and returns `0` for singular matrices.
- **`Matrix::invert_tridiagonal()`** is now complex-safe and falls back to pivoted LU if the recurrence overflows/underflows.
- **`Matrix::right_multiply()`** dispatches directly to `_ptr->right_multiply()` (enabling backend-native matvec); **`Matrix::left_multiply()`** fixed row/column dimension check.
- `swap` is now an ADL hidden friend inside `NCPA::linear` (no global `::swap` overloads).

### `BlockMatrix` & `block_matrix`
- New concrete **`block_matrix<T>`** deriving from `abstract_matrix<T>` (`NCPA/linearalgebra/block_matrix.hpp`).
- **`BlockMatrix<T>`** now inherits from `Matrix<T>` with `Matrix<T>::_ptr` holding `std::unique_ptr<block_matrix<T>>`.
  - Can be passed polymorphically as `Matrix<T>` (including to `block_tridiagonal_linear_system_solver` and `block_outrigger_linear_system_solver`, `Matrix` operators, `MatrixFactory::build(matrix_t::BLOCK)`, etc.) without slicing or null-pointer errors.
- `BlockMatrix::transpose()` now returns `BlockMatrix<T>&` (by reference, overriding `Matrix::transpose()`).
- Fixed `copy(Matrix)`, `swap_columns`, `lower_bandwidth`/`upper_bandwidth`, `diagonals`, `get_diagonal`, `is_symmetric`, `is_block_diagonal`, `is_upper_triangular`, `scale(Matrix)` zeroing, and `block_type()` resizing zero blocks.

### LU, Linear Solvers & `TridiagonalEigensolver`
- **`LUDecomposition::decompose()`** now defaults to **`pivot = true`**, has a virtual destructor, tracks `pivot_sign()` and $O(N)$ `permutation_indices()`, and throws on singular/zero pivots.
- **`BandDiagonalLUDecomposition`** fixed shadowed base members, copy/move/swap/clear, `permutation()` null crash, and `lower()`/`upper()` caching.
- **All 5 linear solvers** (`BASIC`, `BAND_DIAGONAL`, `TRIDIAGONAL`, `BLOCK_TRIDIAGONAL`, `BLOCK_OUTRIGGER`) now:
  - Expose `ready() const` (and `Solver::ready()`).
  - **Cache their factorizations in `set_system_matrix()`**, so calling `solve()` repeatedly for multiple right-hand sides avoids re-factorizing.
  - Handle `N == 1` / `m <= 2` edge cases cleanly.
  - `block_outrigger_linear_system_solver` caches $B$ factors, $Q = B^{-1} U$, and $(I + V^T Q)^{-1}$, and performs the Sherman-Morrison update in $O(m \cdot n)$ instead of $O(m^2)$.
- **`TridiagonalEigensolver`** now accepts any **Hermitian** tridiagonal matrix (covering all real symmetric and complex Hermitian matrices), uses an overflow/underflow-safe Sturm ratio recurrence with count-based bisection (never skipping clustered or repeated eigenvalues), relative tolerance, and complex Euclidean inverse-iteration normalization. `count()` overloads are now `const`.

### `MatrixPolynomial` & `BlockMatrixPolynomial`
- `power(0)` / `get(0)` now throw `std::out_of_range` instead of underflowing.
- `order()` returns `size_t` equal to the highest computed power ($Q, Q^2, \dots, Q^k$) consistently in both classes.

---

## 6. Quick Checklist When Porting a Downstream Application

1. Switch compiler flag to **`-std=c++17`** (and optionally `-Wdeprecated-declarations` to surface legacy usage incrementally).
2. Replace `NCPA::arrays::index_vector` with `std::iota`.
3. Update feature guards from ad-hoc `#ifdef HAVE_GSL` to **`#if NCPA_ENABLE_GSL` / `#if NCPA_ENABLE_LANL`** (from `NCPA/extern.hpp`).
4. Audit any **FFTW real-to-complex** calls using `fft_sign_t::POSITIVE` for sign convention.
5. Migrate `Interpolator1D/2D/3D` + `Extrapolator1D` to **`NCPA::interpolation::Interpolator<T>`**.
6. Migrate `Atmosphere1D/2D/3D` + `AtmosphericProperty1D/2D/3D` + legacy readers to unified **`NCPA::atmos::Atmosphere`**, **`AtmosphericProperty`**, and **`AtmosphereReader`** (`Configurable`).
7. For complex linear algebra, audit `dot()` (bilinear) vs **`hermitian_dot()`** / **`norm()`** / **`adjoint()`**.
8. Reuse `Solver` instances across multiple RHS vectors—`set_system_matrix()` now caches the factorization.
9. Remove any includes of removed orphaned linear algebra headers (`tridiagonal_matrix.hpp`, `outrigger_matrix.hpp`, `linearalgebra/debug.hpp`, etc.).
