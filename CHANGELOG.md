# Changelog

All notable changes to **NCPAlib C++** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-15

### Added
- Initial `1.0.0` unified C++17 release of **NCPAlib C++** (`NCPA::ncpalib` header-only CMake INTERFACE library):
  - **Arrays (`NCPA::arrays`)**: compile-time-rank `SmartArray` / `SmartArrayView`, runtime-rank `SmartVector` / `SmartVectorView`, strided `SmartViewIterator`, `Odometer`, and iterator-range `absorb()` support.
  - **Units (`NCPA::units`)**: physical unit definitions, lambda-based conversions, and `WithUnits<T>` wrappers.
  - **Interpolation (`NCPA::interpolation`)**: unified `Interpolator` facade with GSL, LANL, and nearest-neighbor 1-D/2-D/3-D spline backends.
  - **Atmosphere (`NCPA::atmos`)**: dimension-agnostic `Atmosphere`, polymorphic `AtmosphericProperty` (`ScalarProperty`, `GridProperty<N>`, `PiecewiseStratifiedProperty`), `Configurable` file readers (`NCPAPropReader1D`, `NCPAPropReader2D`, `WRFReader3D`), grid sampling helpers (`sample<N>()`, `sample_axis<N>()`), and unit-aware acoustic/thermodynamic calculations (`t2c`, `c2t`, `tp2d`, `pd2c`, `uv2ws`, `uv2wd`, `uv2wc`, `attenuation_sutherland_bass`).
  - **Linear Algebra (`NCPA::linear`)**: `Vector`, `Matrix`, `BlockMatrix`, `MatrixPolynomial`, `BlockMatrixPolynomial`, `Solver`, and tridiagonal/band-diagonal/LU/eigensystem backends.
  - **Configuration (`NCPA::config`)**: `Parameter`, `Configuration`, `Configurable`, validators, `Argument` / `ArgumentSet`, `CommandLineParser`, and `HelpFormatter`.
  - **Propagation (`NCPA::propagation`)**: `PropagationModel`, `FieldGrid`, `FieldPropagationModel`, `SteppingModel`, `SteppingFieldPropagationModel`, `ParabolicEquationModel`, and `ParabolicEquationStarter` (`generic_starter`, `gaussian_starter`).
  - **DSP, Geographic, Math, Logging, Strings, Files, Cloneable**: FFT (`FFTW3` / `PocketFFT`) and window functions, geographic coordinate/azimuth utilities, math utilities, multi-sink logging, string/file utilities, and CRTP `CloneBase` / `ConcreteCloneBase` / `Cloneable` polymorphic cloning framework.

