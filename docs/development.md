# Developer & Solver Architecture Guide

Architecture, execution sequence, numerical coupling, and source tree organization for `freeBodyFoam`.

---

## 1. Source Tree Structure

```
src/
├── Allwmake                            # Master source build script (ordered dependencies)
├── Allwclean                           # Reverse-order clean script
├── BCs/                                # Boundary condition libraries
│   └── fallingInletVelocity/           # Dynamic accelerating frame inlet BC (libfallingInletVelocity.so)
│       ├── fallingInletVelocityFvPatchVectorField.C
│       └── fallingInletVelocityFvPatchVectorField.H
├── motion/                             # Dynamic mesh & sliding interface motion functions
│   ├── freeBodyRotationalMotion/       # 6DoF coupled solid-body motion solver (libfreeBodyRotationalMotion.so)
│   │   ├── freeBodyRotationalMotion.C
│   │   └── freeBodyRotationalMotion.H
│   └── sixDoFRotatingMotion/           # Alternative single-axis torque motion library (libsixDoFRotatingMotion.so; tested in private propFall case, unvalidated)
│       ├── sixDoFRotatingMotion.C
│       └── sixDoFRotatingMotion.H
├── models/                             # Shared physical models (libfreeFallingModels.so)
│   ├── meanFlowModel/                  # Inflow profiles (constant; powerLaw & tabulated are experimental)
│   │   ├── meanFlowModel.{H,C}
│   │   ├── constant/
│   │   ├── powerLaw/
│   │   └── tabulated/
│   └── externalForces/                 # Active external loads (experimental)
│       ├── bodyLoad.H
│       ├── externalForces.{H,C}
│       ├── externalForceModel.{H,C}
│       ├── constant/                   # constantForce
│       ├── tabulated/                  # tabulatedForce
│       ├── thrust/                     # thrust (global coordinates)
│       └── sixDoFThrust/               # 6DoFThrust / sixDoFThrust (body-fixed coordinates)
├── functionObjects/                    # Diagnostic and logging function objects
│   └── fallingMotion/                  # Runtime trajectory and force monitor (libfreeFallingFunctionObjects.so)
│       ├── fallingMotion.C
│       └── fallingMotion.H
├── solvers/                            # Free-falling dynamic solvers
│   ├── shared/                         # Shared predictor-corrector kinematics & logging headers
│   │   ├── freeBodyFoamVersion.H       # Version macro (FREEBODYFOAM_VERSION)
│   │   ├── createFallingFrameFields.H  # Reads fallingFrameDict and instantiates registered fields
│   │   ├── predictFallingFrameMotion.H # Step predictor for frame velocity, altitude, density, gravity, BCs
│   │   ├── correctFallingFrameMotion.H # Force integration, trapezoidal corrector, diagnostics & CSV log
│   │   └── updateFallingFrameMotion.H  # Backward-compatible wrapper (predict + correct)
│   ├── freeBodyPimpleFoam/             # Incompressible transient solver (3DoF translation, -DFF_INCOMPRESSIBLE)
│   │   ├── freeBodyPimpleFoam.C
│   │   ├── UEqn.H / pEqn.H
│   │   ├── correctPhi.H / setRDeltaT.H
│   │   └── createFallingFrameFields.H / updateFallingFrameMotion.H
│   ├── freeBody6DoFPimpleFoam/         # 6DoF coupled PIMPLE solver (-DFF_INCOMPRESSIBLE -DFF_6DOF)
│   │   ├── freeBody6DoFPimpleFoam.C
│   │   ├── createBodyState.H           # Quaternion, inertia tensor & added inertia initialization
│   │   ├── predictBodyDynamics.H       # Predictor step for body attitude qBody
│   │   ├── correctBodyDynamics.H       # Evaluates moments & integrates Euler equations (RK4)
│   │   ├── UEqn.H / pEqn.H             # Hydrostatic-reduced p_rgh formulation
│   │   └── correctPhi.H / setRDeltaT.H
│   ├── freeBodyRhoPimpleFoam/          # Pressure-based compressible solver (-DFF_COMPRESSIBLE -DFF_PIMPLE_COMPRESSIBLE)
│   │   ├── freeBodyRhoPimpleFoam.C
│   │   ├── UEqn.H / EEqn.H             # Momentum & energy with fallingFrameForce sources
│   │   ├── pEqn.H / pcEqn.H            # Standard & consistent pressure equations (+ transonic switch)
│   │   └── correctPhi.H / setRDeltaT.H
│   └── freeBodyRhoCentralFoam/         # Density-based central-upwind solver (-DFF_COMPRESSIBLE)
│       ├── freeBodyRhoCentralFoam.C
│       ├── readFluxScheme.H            # Kurganov / Tadmor selector from fvSchemes
│       ├── centralCourantNo.H / directionInterpolate.H / setRDeltaT.H
│       └── createFields.H / createFieldRefs.H
└── utilities/
    └── writeFFDict/                    # Automatic fallingFrameDict template generator
        └── writeFFDict.C
```

---

## 2. Solver Execution Sequence

### 2.1 PIMPLE Time-Step Lifecycle (`freeBody6DoFPimpleFoam.C`)

In each time step $\Delta t$, the solver couples non-inertial fluid dynamics with 6DoF rigid-body motion through a predictor-corrector sequence:

```mermaid
flowchart LR
    Start(["Start of Time Step<br/>t^(n+1)"]) --> Step1

    subgraph P1 ["Phase 1: Kinematics Predictors & Mesh Motion"]
        direction TB
        Step1["1. predictFallingFrameMotion.H & predictBodyDynamics.H<br/>• Predict V_frame, altitude, rho, gravity, meanFlow, gh, p_rgh, U BCs<br/>• Advance attitude quaternion qBody by dt using omegaB^(n)<br/>• Update uniform fields attitudeW and attitudeVec"]
        Step2["2. mesh.controlledUpdate()<br/>• libfreeBodyRotationalMotion reads attitude fields<br/>• Inner rotatingZone rotates; cyclicAMI reconnects weights<br/>• Update gh, ghf, p_rgh and correctPhi if mesh changes"]
        Step1 --> Step2
    end

    Step2 --> Step3

    subgraph P2 ["Phase 2: Fluid Solution & Frame Coupling"]
        direction TB
        Step3["3. PIMPLE Outer Corrector Loop<br/>• UEqn.H: Momentum predictor<br/>• pEqn.H: Pressure-continuity loop solving for p_rgh<br/>• Turbulence corrector"]
        Step4["4. correctFallingFrameMotion.H<br/>• Integrate surface traction (p_rgh + gh or p_rgh) -> F_aero<br/>• Evaluate externalForces -> F_ext, M_ext<br/>• Compute a_frame with addedMass & freedom; Heun V_frame & altitude<br/>• Update magUStar, Mach diagnostics, terminal velocity & ground checks"]
        Step3 --> Step4
    end

    Step4 --> Step5

    subgraph P3 ["Phase 3: 6DoF Body Dynamics, Write Hooks & Diagnostics"]
        direction TB
        Step5["5. correctBodyDynamics.H<br/>• Integrate surface moments about origin -> M_aero<br/>• Transform: M_b = R^T * (M_aero + M_ext) with rotFreedom & damping<br/>• RK4 Euler equations with JbEff -> omega_b^(n+1), qBody^(n+1)<br/>• Reconstruct total pressure p = p_rgh + gh"]
        Step6["6. Logging & Write/Stop Hooks<br/>• Check terminalVelocityWrite/Stop, groundInterrupt, machStopper<br/>• Write fields via runTime.writeNow() or runTime.write()<br/>• Log fallingMotion/motion.dat (unless FO active) & 6DoFMotion/motion.dat"]
        Step5 --> Step6
    end
```

### 2.2 Differences Across the Four Solvers

| Solver                     | Frame Predict/Correct                                                                          | Mesh Update                                       | Fluid Loop                                                                                                                                                        | End-of-Step & Logging                                            |
| :------------------------- | :--------------------------------------------------------------------------------------------- | :------------------------------------------------ | :---------------------------------------------------------------------------------------------------------------------------------------------------------------- | :--------------------------------------------------------------- |
| `freeBodyPimpleFoam`     | `predictFallingFrameMotion.H` / `correctFallingFrameMotion.H` (`includeBuoyancy` on/off) | `mesh.controlledUpdate()` inside PIMPLE loop    | `UEqn.H`, `pEqn.H`, turbulence                                                                                                                                | `p = p_rgh + gh`, write/stop hooks, `fallingMotion` CSV      |
| `freeBody6DoFPimpleFoam` | Same + `predictBodyDynamics.H` / `correctBodyDynamics.H`                                   | Same (coupled to `attitudeW` / `attitudeVec`) | Same                                                                                                                                                              | Same + `6DoFMotion/motion.dat` & `eulerAngleDeg`             |
| `freeBodyRhoPimpleFoam`  | Same (compressible `p` + `devRhoReff`, `maxLocalMachNumber`, `machRegime`)             | `mesh.controlledUpdate()` inside PIMPLE loop    | `rhoEqn.H`, `UEqn.H` (`+ rho*fallingFrameForce`), `EEqn.H` (`+ rho*(U & fallingFrameForce)`), `pEqn.H`/`pcEqn.H`, turbulence                        | Write/stop hooks (`triggerMachStopper`), `fallingMotion` CSV |
| `freeBodyRhoCentralFoam` | Same (compressible `p` + `devRhoReff`)                                                     | `mesh.update()` before predictor                | Explicit Kurganov/Tadmor fluxes (`fluxScheme`), density/momentum/energy equations with `fallingFrameForce`, optional viscous step (`!inviscid`), turbulence | Write/stop hooks, `fallingMotion` CSV                          |

Note: If the `fallingMotion` functionObject is configured in `system/controlDict`, `correctFallingFrameMotion.H` automatically detects it (`foMotionActive`) and suppresses its own built-in `postProcessing/fallingMotion/motion.dat` writer to prevent duplicate rows.

---

## 3. Master Compilation, Cleaning & Version Sync

### 3.1 Compilation

Source your OpenFOAM v2412 environment and build all libraries, solvers, and utilities in dependency order via [`Allwmake`](../Allwmake) / [`src/Allwmake`](../src/Allwmake):

```bash
# Source OpenFOAM environment
source /usr/lib/openfoam/openfoam2412/etc/bashrc

# Master build script
./Allwmake
```

Compiled shared libraries installed into `$FOAM_USER_LIBBIN`:

* `libfallingInletVelocity.so`
* `libfreeFallingModels.so`
* `libfreeFallingFunctionObjects.so`
* `libsixDoFRotatingMotion.so`
* `libfreeBodyRotationalMotion.so`

Compiled application binaries installed into `$FOAM_USER_APPBIN`:

* `freeBodyPimpleFoam`
* `freeBody6DoFPimpleFoam`
* `freeBodyRhoPimpleFoam`
* `freeBodyRhoCentralFoam`
* `writeFFDict`

### 3.2 Cleaning

To remove all intermediate compilation object files (`Make/linux*`, `lnInclude/`) in reverse build order:

```bash
./Allwclean
```

### 3.3 Version Metadata Synchronization

CI enforces that the version string in [`VERSION`](../VERSION) matches [`CITATION.cff`](../CITATION.cff), [`.zenodo.json`](../.zenodo.json), and `FREEBODYFOAM_VERSION` in [`src/solvers/shared/freeBodyFoamVersion.H`](../src/solvers/shared/freeBodyFoamVersion.H).

---

## 4. Developer Extensions & Implementing Custom Models

`freeBodyFoam` provides run-time selectable model hierarchies that allow developers to implement custom physical models without modifying solver source code.

### 4.1 Custom Mean Flow Models (`meanFlowModel`)

To implement an atmospheric wind profile or custom altitude-dependent shear layer:

1. Inherit from `Foam::meanFlowModel` in `src/models/meanFlowModel/`.
2. Implement the virtual method:
   ```cpp
   virtual vector velocity(const scalar altitude) const = 0;
   ```
3. Register using the run-time selection macro:
   ```cpp
   addToRunTimeSelectionTable(meanFlowModel, myCustomWindModel, dictionary);
   ```

### 4.2 Custom External Force Models (`externalForceModel`)

To couple active propulsion, parachute deceleration, or control surface aerodynamics:

1. Inherit from `Foam::externalForceModel` in `src/models/externalForces/`.
2. Implement the evaluation method returning a `bodyLoad` container (holding global-frame `force` and `moment`):

   ```cpp
   virtual bodyLoad evaluate
   (
       const scalar t,
       const quaternion& q = quaternion::I
   ) const = 0;
   ```

   where `bodyLoad` provides:
   ```cpp
   vector force;   // Total force in global reference frame [N]
   vector moment;  // Total moment about centre of mass in global frame [N*m]
   ```

   Note: `externalForces::evaluate(t, mesh)` automatically queries `attitudeW` and `attitudeVec` from `mesh` when running in 6DoF mode and passes the normalized quaternion `q` to each active force model.
3. Register using the run-time selection macro:

   ```cpp
   addToRunTimeSelectionTable(externalForceModel, myCustomForceModel, dictionary);
   ```

### 4.3 Custom Boundary Conditions

To create specialized far-field or body-mounted boundary conditions:

1. Inherit from `mixedFvPatchField<vector>` or `fixedValueFvPatchField<vector>`.
2. Look up the uniform frame kinematics registered on `mesh` / `db()` (e.g., `relativeVelocity`, `frameVelocity`, `frameAcceleration`):
   ```cpp
   const uniformDimensionedVectorField& frameVel =
       db().lookupObject<uniformDimensionedVectorField>("frameVelocity");
   ```
3. Implement `updateCoeffs()` to evaluate patch-face relative velocity and apply directional inflow/outflow switching.
