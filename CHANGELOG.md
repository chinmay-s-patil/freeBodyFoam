# Changelog

All notable changes to `freeBodyFoam` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.0] - 2026-12-14

### Breaking
- **`sixDoFRotatingMotion` required keywords**: `axis`, `momentOfInertia`, and `rhoInf` are now required in `constant/dynamicMeshDict` (the previous hardcoded defaults and unused `mass_` member were removed). Any case that relied on the old defaults will now exit with a `FatalError` at startup unless these entries are explicitly provided.
- **`patches` validation in `fallingFrameDict`**: `patches` is now parsed as a `wordRes` (supporting regexes and patch groups) and pre-resolved to `patchIDs` at startup. Cases where `patches` matches no mesh patches now fail immediately with a `FatalError`.

### Changed
- **Dictionary Keyword Standardization (with Backward-Compatible Fallbacks)**:
  - `fallingFrameDict` & `fallingInletVelocity`: `initialVelocity` (replacing `u0`), `planetaryRadius` (replacing `earthRadius`), `groundPressure` (replacing `seaLevelPressure`).
  - `freeBody6DoFPimpleFoam`: `body` subdictionary (replacing `rotor`), `origin` (replacing `hubOrigin`), `momentOfInertia` (replacing `inertiaPrincipal`), and `addedMomentOfInertia` (replacing `addedInertiaPrincipal`).
  - `writeFFDict` utility updated to emit `initialVelocity` and `gravity` in generated `constant/fallingFrameDict` templates.
- **Registered Field & Patch Selection Improvements**:
  - Renamed registered uniform density field from `rhoAtmosphere` to `fluidDensity` across shared solver headers (`createFallingFrameFields.H`, `predictFallingFrameMotion.H`, `correctFallingFrameMotion.H`); `fallingMotion` function object supports both `fluidDensity` and legacy `rhoAtmosphere`.
- **6DoF & Motion Solver Refinements**:
  - Renamed `freeBody6DoFPimpleFoam` rotational includes from `createRotorState.H`, `predictRotorDynamics.H`, and `correctRotorDynamics.H` to `createBodyState.H`, `predictBodyDynamics.H`, and `correctBodyDynamics.H`, and updated console prefix to `freeBody6DoF Motion:`.
  - Added optional `region` keyword (default `region0`) to `freeBodyRotationalMotion`.
- **Diagnostics & Documentation**:
  - Updated `correctFallingFrameMotion.H` console logging to report `Fgravity` along whichever axis `(X)`, `(Y)`, or `(Z)` it is aligned with (or as a 3D vector) and to print `Faero` as a full 3D vector.
  - Updated `README.md`, `docs/models.md`, `docs/dictionary.md`, `docs/tutorials.md`, `docs/validation.md`, and `docs/development.md` to match current solver behavior, keywords, and file paths.
  - Updated `.gitignore`.

### Deprecated
The following legacy aliases and field names are still accepted as fallbacks in `0.2.0` but will be removed in a future release:
- `fallingFrameDict` & `fallingInletVelocity`: `u0` (use `initialVelocity`), `earthRadius` (use `planetaryRadius`), `seaLevelPressure` (use `groundPressure`).
- `freeBody6DoFPimpleFoam` (`fallingFrameDict`): `rotor` subdictionary (use `body`), `hubOrigin` (use `origin`), `inertiaPrincipal` (use `momentOfInertia`), `addedInertiaPrincipal` (use `addedMomentOfInertia`).
- `fallingMotion` function object: `rhoAtmosphere` field lookup fallback (solvers now register `fluidDensity`).

## [0.1.0] - 2026-11-12

### Added
- Initial public release of `freeBodyFoam` for OpenFOAM v2412:
  - Four accelerating-reference-frame solvers: `freeBodyPimpleFoam`, `freeBody6DoFPimpleFoam`, `freeBodyRhoPimpleFoam`, and `freeBodyRhoCentralFoam`.
  - Custom libraries: `libfallingInletVelocity.so`, `libfreeFallingModels.so`, `libfreeFallingFunctionObjects.so`, `libfreeBodyRotationalMotion.so`, and `libsixDoFRotatingMotion.so`.
  - Case setup utility `writeFFDict`.
  - Tutorial cases (`theRodDrop`, `rodRoller`, `steelBallRun`) and ASME V&V 20 verification & validation suite.
  - Zenodo DOI metadata (`CITATION.cff`, `.zenodo.json`) and CI/release workflows.

[Unreleased]: https://github.com/chinmay-s-patil/freeBodyFoam/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/chinmay-s-patil/freeBodyFoam/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/chinmay-s-patil/freeBodyFoam/releases/tag/v0.1.0
