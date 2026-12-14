# Dictionary Reference: `fallingFrameDict`, `dynamicMeshDict` & `controlDict`

Configuration keywords, subdictionaries, physical units, boundary conditions, and setup templates for `freeBodyFoam`.

---

## 1. File Placement

In a `freeBodyFoam` case, the kinematics and reference frame properties reside in the `constant/` directory:

```
case/
├── 0/
│   ├── U                       # Flow velocity with fallingInletVelocity
│   ├── p_rgh                   # Hydrostatic-reduced pressure (incompressible solvers)
│   ├── p                       # Static pressure (compressible solvers)
│   └── T                       # Static temperature (compressible solvers)
├── constant/
│   ├── dynamicMeshDict         # Mesh motion solver & sliding cyclicAMI controls
│   ├── fallingFrameDict        # Frame acceleration, 6DoF body mass, inertia, freedoms, models
│   ├── transportProperties     # Fluid viscosity nu (incompressible solvers)
│   ├── thermophysicalProperties# Equation of state & transport (compressible solvers)
│   └── turbulenceProperties    # Simulation type (laminar / RAS / LES)
└── system/
    ├── controlDict             # Solver application & optional fallingMotion functionObject
    ├── fvSchemes               # Discretization schemes (& fluxScheme for rhoCentral)
    └── fvSolution              # Linear solvers & PIMPLE / LTS controls
```

To generate a fully commented starter `constant/fallingFrameDict` in any case directory, run the bundled utility:

```bash
writeFFDict
```

---

## 2. Keyword Reference: `fallingFrameDict`

Located at `constant/fallingFrameDict`.

### 2.1 Translational & Environmental Reference Frame Keywords

| Keyword | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `initialVelocity` / `u0` | `vector` | `(0 0 0)` | Initial velocity vector of falling body in world frame [m/s] (`initialVelocity` takes precedence). |
| `gravity` / `acceleration` | `vector` | `(0 -9.81 0)` | Planetary gravity vector $\mathbf{g}$ [m/s$^2$] (`gravity` takes precedence if present). |
| `initialAcceleration` | `vector` | `cmptMultiply(g + F_ext(0)/m, freedom)` | Prescribed initial frame acceleration at $t = 0$ [m/s$^2$]. Critical for hydrodynamic release where added mass modifies release acceleration ($a(0) \ne g$). |
| `patches` | `wordRes` | *(required)* | Boundary patch names, regexes, or patch groups of the falling body over which forces/moments are integrated. |
| `mass` | `scalar` | *(required)* | Total dry mass of the falling body $m_{\text{body}}$ [kg] (must be $> 0$). |
| `addedMass` | `vector` | `(0 0 0)` | Directional hydrodynamic added mass vector $(m_{a,x}, m_{a,y}, m_{a,z})$ added to body inertia in frame acceleration update [kg]. |
| `includeBuoyancy` | `bool` | `true` | *(Incompressible only)* Reconstructs total surface pressure $p = p_{\mathrm{rgh}} + \rho_f (\mathbf{g} - \mathbf{a}_{\mathrm{frame}}) \cdot \mathbf{r}$ on body patches to capture Archimedean and apparent buoyancy. When `false`, integrates $p_{\mathrm{rgh}}$ alone. |
| `freedom` | `vector` | `(1 1 1)` (`6DoF`) / `(0 1 0)` (`3DoF`) | Directional translational freedom mask $(M_x, M_y, M_z) \in \{0, 1\}^3$. Defaults to `(1 1 1)` in `freeBody6DoFPimpleFoam` and `(0 1 0)` in 3DoF solvers. |
| `rhoInf` | `scalar` | `1.204` | Fluid reference density $\rho_f$ [kg/m$^3$] (must be $> 0$). Used for incompressible force normalization and as reference density in `altitudeBased`. |
| `densityModel` | `word` | `rhoInf` | Density model: `rhoInf` (constant $\rho_{\mathrm{inf}}$) or `altitudeBased` (exponential barometric decay $\rho(z) = \rho_{\mathrm{inf}}\exp(-\Delta z / H_s)$). In compressible solvers, flow density comes from the EoS while `fluidDensity` tracks the barometric reference for diagnostics. |
| `gravityModel` | `word` | `constant` | Gravity variation model: `constant` or `altitudeBased` (inverse-square $\mathbf{g}(z) = \mathbf{g}_0 [R_p / (R_p + \Delta z)]^2$). |
| `initialAltitude` | `scalar` | `0.0` | Initial altitude $z_0$ at $t = 0$ [m]. Must be $> \text{groundAltitude}$ if `groundInterrupt` is `on`. |
| `groundAltitude` | `scalar` | `0.0` | Ground reference altitude $z_{\mathrm{ground}}$ [m] used as the zero-datum for `altitudeBased` models and `groundInterrupt`. |
| `groundInterrupt` | `Switch` | `off` | Writes fields and terminates simulation cleanly if body altitude reaches ground level ($z \le z_{\text{ground}}$). |
| `scaleHeight` | `scalar` | `8400.0` | Atmospheric scale height $H_s$ [m] for `densityModel altitudeBased`. |
| `planetaryRadius` / `earthRadius` | `scalar` | `6371000.0` | Planetary radius $R_p$ [m] for `gravityModel altitudeBased` (`planetaryRadius` takes precedence). |
| `gamma` | `scalar` | `1.4` | Ratio of specific heats $\gamma$ *(incompressible solvers only)*, used to estimate diagnostic speed of sound and Mach number. |
| `groundPressure` / `seaLevelPressure` | `scalar` | `101325.0` | Ground reference pressure $p_0$ [Pa] *(incompressible solvers only)*, used with `gamma` for diagnostic speed of sound (`groundPressure` takes precedence). |
| `speedOfSound` | `scalar` | `343.0` | Fallback reference speed of sound [m/s] used in compressible solvers if no undisturbed non-body boundary faces exist. |
| `writeMotionLog` | `Switch` | `on` | Enables built-in solver CSV logging to `postProcessing/fallingMotion/motion.dat`. Automatically suppressed when the `fallingMotion` functionObject is active to avoid duplicate writes. |

### 2.2 Hydrodynamic, Added Mass & Buoyancy Keywords

In dense fluids or liquid settling where fluid density is comparable to body density ($\rho_f / \rho_{\text{body}} \sim \mathcal{O}(1)$), three parameters govern buoyancy and inertial coupling:

#### `includeBuoyancy` (`bool`, default: `true`)

In incompressible solvers, OpenFOAM solves for hydrostatic-reduced pressure $p_{\mathrm{rgh}} = p - \rho_f (\mathbf{g} - \mathbf{a}_{\mathrm{frame}}) \cdot \mathbf{r}$ to eliminate hydrostatic head terms from the momentum equation. When `includeBuoyancy true` (the default), the solver reconstructs total face pressure during boundary traction integration:
$$p_{\mathrm{face}} = p_{\mathrm{rgh}} + \rho_f (\mathbf{g} - \mathbf{a}_{\mathrm{frame}}) \cdot \mathbf{r} \quad (\text{or } p_{\mathrm{rgh}} + gh)$$
This captures both Archimedean hydrostatic buoyancy ($\rho_f V_{\mathrm{body}} \mathbf{g}$) and apparent buoyancy ($\rho_f V_{\mathrm{body}} \mathbf{a}_{\mathrm{frame}}$) directly.

Keep this setting `true` for physical settling, hydrodynamic benchmarks (such as `uhlmann_sphere` and `theRodDrop`), and whenever body mass is set to the true dry mass $m = \rho_p V_{\mathrm{body}}$. Set it to `false` only for pure aerodynamic studies where buoyancy is negligible, or when configuring body mass with an already submerged effective weight $(\rho_p - \rho_f) V_{\mathrm{body}}$.

#### `addedMass` (`vector`, default: `(0 0 0)`)

Directional hydrodynamic added mass $(m_{a,x}, m_{a,y}, m_{a,z})$ in kilograms. In the frame acceleration update at timestep $n+1$:
$$m_{\mathrm{eff},d} = m_{\mathrm{body}} + m_{a,d}$$
$$a_{d}^{n+1} = \frac{F_{\mathrm{net},d}^{n+1} + m_{a,d} a_{d}^n}{m_{\mathrm{eff},d}} \cdot M_{\mathrm{freedom},d}$$
where $F_{\mathrm{net}} = m_{\mathrm{body}} \mathbf{g} + \mathbf{F}_{\mathrm{aero}} + \mathbf{F}_{\mathrm{ext}}$.

In dense fluids, added mass represents the inertia of surrounding fluid displaced during body acceleration (for example, $m_a = \frac{1}{2}\rho_f V_{\mathrm{sphere}}$ for a 3D sphere). Setting `addedMass` prevents numerical instability and gives the proper physical acceleration response.

#### `initialAcceleration` (`vector`, default: dynamic gravity masked by freedom)

Prescribes the exact frame acceleration $\mathbf{a}_{\mathrm{frame}}(t = 0)$ in $\text{m/s}^2$. If omitted, the solver initializes acceleration from gravity and external loads:
$$\mathbf{a}_0 = \left(\mathbf{g} + \frac{\mathbf{F}_{\mathrm{ext}}(0)}{m_{\mathrm{body}}}\right) \odot \mathbf{M}_{\mathrm{freedom}}$$

In hydrodynamic release tests with buoyancy and added mass, the physical release acceleration is smaller than $g$:
$$a(0) = \frac{(\rho_p - \rho_f) V}{m_{\mathrm{body}} + m_a} g$$
For example, in the Uhlmann sphere benchmark ($\rho_p/\rho_f = 1.5$, $m_a = 0.5 \rho_f V$, $g = -1.0\text{ m/s}^2$), $a(0) = \frac{1.5 - 1.0}{1.5 + 0.5}(-1.0) = -0.25\text{ m/s}^2$. Setting `initialAcceleration (0 -0.25 0)` provides this exact initial state to both the solver and [`fallingInletVelocity`](../src/BCs/fallingInletVelocity/fallingInletVelocityFvPatchVectorField.H), avoiding unphysical startup shock at $t = 0$.

### 2.3 Natural Terminal Velocity Detection & Mach Regime Controls

#### Terminal Velocity Detection (All Solvers)

The solver maintains an $O(1)$ circular ring buffer of recent frame velocities and accelerations to detect steady terminal descent automatically:

| Keyword | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `terminalVelocityTolerance` | `scalar` | `1e-3` | Maximum allowed speed spread $(\max |\mathbf{V}| - \min |\mathbf{V}|)$ across the sampling window [m/s] (must be $> 0$). |
| `terminalAccelerationTolerance` | `scalar` | `1e-3` | Maximum allowed mean acceleration magnitude $\|\bar{\mathbf{a}}\|$ across the sampling window [m/s$^2$] (must be $> 0$). |
| `terminalVelocitySamples` | `label` | `20` | Number of time steps in the moving ring buffer (clamped to $\ge 2$). |
| `terminalVelocityWrite` | `Switch` | `on` | Force-writes all fields (`runTime.writeNow()`) on the first step terminal velocity is detected. |
| `terminalVelocityStop` | `Switch` | `off` | Terminates the simulation cleanly after writing when terminal velocity is detected. |

#### Dynamic Mach Regime Controls (`freeBodyRhoPimpleFoam` only)

In [`freeBodyRhoPimpleFoam`](../src/solvers/freeBodyRhoPimpleFoam/freeBodyRhoPimpleFoam.C), transonic pressure-equation terms (`PIMPLE.transonic` in `system/fvSolution`) can be controlled statically or switched dynamically during descent:

| Keyword | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `machRegime` | `word` | `subsonic` | Solver transonic mode: `subsonic` (or `off`), `transonic` (or `on`), or `auto` (or `autoSwitch`). |
| `machCutOff` / `machRegimeSwitchCutOff` | `scalar` | `0.7` | Peak local cell Mach number threshold (`maxLocalMachNumber`) that triggers `auto` mode (`machCutOff` takes precedence). |
| `machAction` / `machRegimeAction` | `word` | `switch` | Action when `maxLocalMachNumber >= machCutOff` in `auto` mode: `switch` (sets `PIMPLE.transonic true` in memory) or `stop` (writes fields and halts simulation). |

### 2.4 Rotational Subdictionary: `body` (Legacy Alias: `rotor`)

Used by [`freeBody6DoFPimpleFoam`](../src/solvers/freeBody6DoFPimpleFoam/freeBody6DoFPimpleFoam.C). Entries are read from the `body { ... }` subdictionary (or legacy `rotor { ... }`, or directly from `fallingFrameDict` if omitted):

| Keyword | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `origin` / `hubOrigin` | `point` | `(0 0 0)` | Center of rotation / center of mass $\mathbf{r}_{\text{origin}}$ in body coordinates [m] (`origin` takes precedence). |
| `momentOfInertia` / `inertiaPrincipal` | `vector` | *(required)* | Principal moments of inertia $(I_{xx}, I_{yy}, I_{zz})$ [kg$\cdot$m$^2$] (mandatory, all components must be $> 0$; `momentOfInertia` takes precedence). |
| `addedMomentOfInertia` / `addedInertiaPrincipal` | `vector` | `(0 0 0)` | Principal hydrodynamic added moments of inertia $(I_{a,xx}, I_{a,yy}, I_{a,zz})$ [kg$\cdot$m$^2$] added to `momentOfInertia` to form effective inertia $\mathbf{J}_{b,\mathrm{eff}}$, with explicit added-inertia stabilization. |
| `meshTiltAngleDeg` | `scalar` | *(none)* | Optional pre-tilt angle [deg] about `meshTiltAxis` to rotate diagonal `momentOfInertia` into the solver/mesh frame: $\mathbf{J}_b = \mathbf{R}_0 \mathbf{J}_{b,\mathrm{diag}} \mathbf{R}_0^T$. |
| `meshTiltAxis` | `vector` | `(1 0 0)` | Axis for `meshTiltAngleDeg`. |
| `meshTiltOrientation` | `tensor` | *(none)* | Explicit rotation tensor $\mathbf{R}_0$ to pre-rotate diagonal `momentOfInertia` (used if `meshTiltAngleDeg` is absent). |
| `inertiaTensor` | `tensor` | *(none)* | Explicit full $3 \times 3$ inertia tensor $\mathbf{J}_b$ [kg$\cdot$m$^2$] in the solver/mesh frame (used if neither `meshTiltAngleDeg` nor `meshTiltOrientation` is present). |
| `rotationFreedom` | `vector` | `(1 1 1)` | 3D rotational freedom mask $(R_{\text{roll}}, R_{\text{pitch}}, R_{\text{yaw}}) \in \{0, 1\}^3$. |
| `initialOmega` | `vector` | `(0 0 0)` | Initial angular velocity vector $\boldsymbol{\omega}_0$ in body principal frame [rad/s]. |
| `initialOrientation` | `tensor` | *(none)* | Direct $3\times 3$ initial orientation tensor (body $\to$ world) to initialize the attitude quaternion (takes precedence over `initialAngleDeg`). |
| `initialAxis` | `vector` | `(1 0 0)` | Initial rotation axis for attitude angle specification. |
| `initialAngleDeg` | `scalar` | `0.0` | Initial attitude angle about `initialAxis` [degrees]. |
| `damping` | `vector` | `(0 0 0)` | Linear rotational aerodynamic damping coefficients $[\text{N}\cdot\text{m}\cdot\text{s/rad}]$. |
| `report` | `Switch` | `true` | Outputs angular velocity (rad/s & RPM), Euler angles, and moments to console at each time step. |

### 2.5 Diagnostic Logging: `print` Subdictionary & `fallingMotion` Function Object

#### Built-in Solver `print` Subdictionary (`constant/fallingFrameDict`)

Controls console diagnostics printed by the solver at each time step when `print { ... }` is present in `fallingFrameDict`:

| Key | Solver Default | `fallingMotion` FO Default | Description |
| :--- | :--- | :--- | :--- |
| `frameVel` | `true` | `true` | Instantaneous frame velocity $\mathbf{V}_{\mathrm{frame}}$ [m/s]. |
| `frameAcc` | `true` | `true` | Instantaneous frame acceleration $\mathbf{a}_{\mathrm{frame}}$ [m/s$^2$]. |
| `altitude` | `true` | `true` | Integrated trajectory altitude $z$ [m]. |
| `meanFlow` | `false` | `true` | Ambient mean flow velocity $\mathbf{U}_{\mathrm{mean}}(z)$ [m/s]. |
| `relativeVel` | `false` | `true` | Freestream relative velocity $\mathbf{U}_{\mathrm{rel}} = \mathbf{U}_{\mathrm{mean}} - \mathbf{V}_{\mathrm{frame}}$ [m/s]. |
| `speedOfSound` | `true` | `true` | Speed of sound $a_{\mathrm{sound}}$ [m/s]. |
| `machNumber` | `true` | `true` | Freestream Mach number $Ma = |\mathbf{U}_{\mathrm{rel}}| / a_{\mathrm{sound}}$. |
| `maxLocalMachNumber` | `true` (`rhoPimple`) | `false` | Peak cell local Mach number (when `maxLocalMachNumber` is registered). |
| `dynamicPressure` | `false` | `false` | Dynamic pressure $q = \frac{1}{2} \rho_{\mathrm{atm}} |\mathbf{U}_{\mathrm{rel}}|^2$ [Pa]. |
| `pressureForce` | `false` | `false` | Integrated surface pressure force $\mathbf{F}_{\mathrm{press}}$ [N]. |
| `viscousForce` | `false` | `false` | Integrated surface viscous shear force $\mathbf{F}_{\mathrm{visc}}$ [N]. |
| `aeroForce` | `true` | `true` | Total fluid force $\mathbf{F}_{\mathrm{aero}} = \mathbf{F}_{\mathrm{press}} + \mathbf{F}_{\mathrm{visc}}$ [N]. |
| `gravityForce` | `true` | `true` | Gravitational force $m \mathbf{g}$ [N]. |
| `externalForce` | `true` *(if enabled or listed)* | `true` | Active external force $\mathbf{F}_{\mathrm{ext}}$ [N]. |
| `netForce` | `true` | `true` | Net translational force $\mathbf{F}_{\mathrm{net}} = \mathbf{F}_{\mathrm{grav}} + \mathbf{F}_{\mathrm{aero}} + \mathbf{F}_{\mathrm{ext}}$ [N]. |

#### `fallingMotion` Function Object (`system/controlDict`)

The optional [`fallingMotion`](../src/functionObjects/fallingMotion/fallingMotion.H) function object (`libfreeFallingFunctionObjects.so`) reads the uniform fields registered by the solver and provides configurable interval logging and console output:

```foam
// system/controlDict
functions
{
    fallingMotion
    {
        type            fallingMotion;
        libs            ("libfreeFallingFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   1;
        region          region0;    // Optional mesh region (default: region0)
        writeCSV        on;         // Write postProcessing/fallingMotion/motion.dat (default: on)

        print
        {
            frameVel            on;
            frameAcc            on;
            altitude            on;
            pressureForce       off;
            viscousForce        off;
            aeroForce           on;
            gravityForce        on;
            netForce            on;
            externalForce       on;
            meanFlow            on;
            relativeVel         on;
            speedOfSound        on;
            machNumber          on;
            maxLocalMachNumber  off;
            dynamicPressure     off;
        }
    }
}
```

When `fallingMotion` is present in `controlDict`, the solver's built-in CSV logger automatically yields to it so `postProcessing/fallingMotion/motion.dat` is never written twice.

#### Generated Output Files & Registered Fields

1. **`postProcessing/fallingMotion/motion.dat`** (35 columns, written by all solvers):
   `Time`, `Altitude`, `Vx Vy Vz`, `Ax Ay Az`, `g_x g_y g_z`, `rho`, `a_sound`, `Mach`, `Umean_x Umean_y Umean_z`, `Urel_x Urel_y Urel_z`, `Fpress_x Fpress_y Fpress_z`, `Fvisc_x Fvisc_y Fvisc_z`, `Faero_x Faero_y Faero_z`, `Fgrav_x Fgrav_y Fgrav_z`, `Fnet_x Fnet_y Fnet_z`, `Fext_x Fext_y Fext_z`.
2. **`postProcessing/6DoFMotion/motion.dat`** (17 columns, written by `freeBody6DoFPimpleFoam`):
   `Time(s)`, `Omega_x/y/z(rad/s)`, `RPM_x/y/z`, `Moment_x/y/z(N.m)`, `Angle_x/y/z(deg)`, `Quat_w/x/y/z`.
3. **Registered `uniform/` fields** (automatically checkpointed for restarts):
   `frameVelocity`, `frameAcceleration`, `altitude`, `gravity`, `fluidDensity`, `pressureForce`, `viscousForce`, `aeroForce`, `gravityForce`, `externalForce`, `externalMoment`, `netForce`, `meanFlowVelocity`, `relativeVelocity`, `speedOfSound`, `machNumber`, `maxLocalMachNumber` (`freeBodyRhoPimpleFoam`); plus `attitudeW`, `attitudeVec`, `angularVelocity`, `aeroMoment`, `eulerAngleDeg` (`freeBody6DoFPimpleFoam`).
4. **Spatial volume fields** (auto-written):
   `magUStar` ($|\mathbf{U}| / \max(|\mathbf{V}_{\mathrm{frame}}|, 1.0)$) in all solvers, and reconstructed total pressure `p` ($p_{\mathrm{rgh}} + gh$) in incompressible solvers.

### 2.6 Atmospheric Mean Flow & External Forces: `meanFlow` & `externalForces`

`libfreeFallingModels.so` provides runtime-selectable ambient wind and active load models under `constant/fallingFrameDict`. In the current release, only `meanFlow` with `model constant` is exercised in tutorials/validation; `powerLaw`, `tabulated`, and all `externalForces` models are compiled and **experimental** (unvalidated in the public benchmark suite).

#### `meanFlow` Subdictionary (`meanFlowModel`)

| `model` | Keywords | Type | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `constant` | `velocity` | `vector` | `(0 0 0)` | Uniform constant wind velocity $\mathbf{U}_{\mathrm{mean}}$ [m/s]. |
| `powerLaw` | `groundHeight` | `scalar` | `0.0` | Ground elevation $z_0$ [m] ($\mathbf{U} = \mathbf{0}$ for $z \le z_0$). |
| | `referenceHeight` | `scalar` | `10.0` | Reference height $z_{\mathrm{ref}} > z_0$ [m]. |
| | `referenceVelocity` | `vector` | `(0 0 0)` | Wind velocity $\mathbf{U}_{\mathrm{ref}}$ at $z_{\mathrm{ref}}$ [m/s]. |
| | `exponent` | `scalar` | `0.14` | Power-law shear exponent $\alpha$. |
| `tabulated` | `table` | `List<(scalar vector)>` | `()` | List of `(altitude (Ux Uy Uz))` pairs; automatically sorted by altitude, linearly interpolated, and clamped outside table bounds. |

```foam
// Example: atmospheric boundary-layer power-law shear
meanFlow
{
    model               powerLaw;
    groundHeight        0.0;
    referenceHeight     10.0;
    referenceVelocity   (8.0 0.0 0.0);
    exponent            0.14;
}

// Example: altitude-tabulated wind profile
meanFlow
{
    model               tabulated;
    table
    (
        (     0.0   (  5.0  0.0  0.0 ) )
        (  1000.0   ( 12.0  0.0  0.0 ) )
        ( 10000.0   ( 40.0  0.0  0.0 ) )
    );
}
```

#### `externalForces` Subdictionary (`externalForceModel`)

Top-level keys inside `externalForces`:
- `enabled` (`bool`, default `true` if `externalForces` subdict is present): master switch.
- `forces { <name> { ... } }`: one or more named force subdictionaries, each requiring `type` and optional `active` (`bool`, default `true`):

| `type` | Keywords | Type | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `constantForce` | `force` | `vector` | *(required)* | Constant force in global coordinates [N]. |
| | `applicationPoint` | `point` | `(0 0 0)` | Lever arm from CoM in global coordinates [m] ($\mathbf{M} = \mathbf{r} \times \mathbf{F}$). |
| `tabulatedForce` | `table` | `List<(scalar vector)>` | *(required)* | Strictly increasing `(time (Fx Fy Fz))` pairs. |
| | `interpolation` | `word` | `linear` | Interpolation scheme (`linear`). |
| | `outOfRange` | `word` | `zero` | Behavior outside time bounds: `zero`, `hold`, or `clamp`. |
| | `applicationPoint` | `point` | `(0 0 0)` | Lever arm from CoM in global coordinates [m]. |
| `thrust` | `direction` | `vector` | *(required)* | Global thrust direction (normalized internally). |
| | `magnitude` | `scalar` | *(required)* | Thrust magnitude [N]. |
| | `startTime` / `endTime` | `scalar` | `0.0` / `GREAT` | Active burn window $[t_{\mathrm{start}}, t_{\mathrm{end}}]$ [s]. |
| | `applicationPoint` | `point` | `(0 0 0)` | Lever arm from CoM in global coordinates [m]. |
| `6DoFThrust` *(alias `sixDoFThrust`)* | `direction` | `vector` | *(required)* | Thrust direction in **body-fixed coordinates**, rotated dynamically by $\mathbf{q}$. |
| | `magnitude` | `scalar` | *(required)* | Thrust magnitude [N]. |
| | `startTime` / `endTime` | `scalar` | `0.0` / `GREAT` | Active burn window $[t_{\mathrm{start}}, t_{\mathrm{end}}]$ [s]. |
| | `applicationPoint` | `point` | `(0 0 0)` | Lever arm from CoM in **body-fixed coordinates** [m]. |

```foam
externalForces
{
    enabled         yes;
    forces
    {
        rocketThrust
        {
            type              6DoFThrust;
            active            yes;
            direction         (1 0 0);
            magnitude         1200;
            startTime         0.0;
            endTime           4.0;
            applicationPoint  (-0.45 0 0);
        }
    }
}
```

---

## 3. Keyword Reference: `dynamicMeshDict`

Located at `constant/dynamicMeshDict`. Controls dynamic mesh motion and rotating zones.

### 3.1 `freeBodyRotationalMotion` (Coupled 6DoF Quaternion Motion)

| Keyword | Type | Example | Description |
| :--- | :--- | :--- | :--- |
| `libs` / `motionSolverLibs` | `wordList` | `("libfreeBodyRotationalMotion.so")` | Shared motion library to load (`motionSolverLibs (fvMotionSolvers "libfreeBodyRotationalMotion.so");`). |
| `dynamicFvMesh` | `word` | `dynamicMotionSolverFvMesh` | Dynamic mesh class (`staticFvMesh` for non-rotating bodies; `dynamicMotionSolverFvMesh` for rotating zones). |
| `motionSolver` | `word` | `solidBody` | Mesh motion solver algorithm. |
| `cellZone` | `word` | `rotatingZone` | Target `cellZone` undergoing rigid-body rotation. |
| `solidBodyMotionFunction` | `word` | `freeBodyRotationalMotion` | Driven by `attitudeW` and `attitudeVec` registered by `freeBody6DoFPimpleFoam` (legacy alias: `tFFRotationalMotion`). |
| `origin` | `point` | `(0 0 0)` | Pivot center of rotation [m]. |
| `region` | `word` | `region0` | Optional mesh region name for multi-region cases (default: `region0`). |

### 3.2 `sixDoFRotatingMotion` (Standalone Single-Axis Torque Motion)

`libsixDoFRotatingMotion.so` provides an alternative `solidBodyMotionFunction` (`sixDoFRotatingMotion`) that integrates single-axis aerodynamic torque directly via OpenFOAM's `forces` functionObject (tested in the private `propFall` case suite; unvalidated in the public benchmark suite). It logs to `postProcessing/sixDoFRotatingMotion/motion.dat` and checkpoints state to `<time>/uniform/sixDoFRotatingMotionState`.

| Keyword | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `origin` | `point` | `(0 0 0)` | Rotation pivot / center of forces [m]. |
| `axis` | `vector` | *(required)* | Spin axis vector (normalized internally). |
| `patches` | `wordRes` | *(required)* | Body patch name(s) or regexes for torque integration. |
| `momentOfInertia` | `scalar` | *(required)* | Scalar moment of inertia about `axis` [kg$\cdot$m$^2$]. |
| `omega0` | `scalar` | `0.0` | Initial angular velocity about `axis` [rad/s]. |
| `damping` | `scalar` | `0.0` | Linear rotational damping coefficient [N$\cdot$m$\cdot$s/rad]. |
| `rhoInf` | `scalar` | *(required)* | Reference fluid density [kg/m$^3$]. |
| `rho` | `word` | `rhoInf` | Density field name (`rhoInf` or `rho`). |
| `report` | `bool` | `true` | Print time, torque, angular rate ($\text{rad/s}$ and RPM), and angle to console. |

---

## 4. Minimal Working Templates

### 4.1 Template 1: Generic Template (Static Mesh Vertical Fall)

For symmetric or non-rotating bodies falling along a single axis without dynamic mesh deformation (e.g. 1D descent in `theRodDrop`):

```foam
// constant/fallingFrameDict
initialVelocity     ( 0 0 0 );
acceleration        ( 0 -9.81 0 );
patches             ( body );
mass                1000.0;
freedom             ( 0 1 0 );
rhoInf              1.204;
densityModel        rhoInf;
gravityModel        constant;
groundInterrupt     off;

// constant/dynamicMeshDict
dynamicFvMesh       staticFvMesh;
```

### 4.2 Template 2: 2D Transverse Cylinder with Axial Spin (`rodRoller`)

Constrained 6DoF with vertical $Y$-fall and axial $Z$-rotation using `cyclicAMI`:

```foam
// constant/fallingFrameDict
initialVelocity     ( 0 0 0 );
gravity             ( 0 -9.81 0 );
patches             ( rod );
mass                0.4932;
freedom             ( 0 1 0 );      // Fall constrained to Y
rhoInf              1.204;
densityModel        rhoInf;

body
{
    origin            (0 0 0);
    momentOfInertia   (1.52e-4 1.52e-4 9.864e-5);
    rotationFreedom   (0 0 1);      // Rotation constrained to Z
    initialOmega      (0 0 10.0);   // Initial spin 10 rad/s
    report            true;
}

// constant/dynamicMeshDict
libs                    ("libfreeBodyRotationalMotion.so");
dynamicFvMesh           dynamicMotionSolverFvMesh;
motionSolver            solidBody;
cellZone                rotatingZone;
solidBodyMotionFunction freeBodyRotationalMotion;
origin                  (0 0 0);
```

### 4.3 Template 3: True 3D Unrestricted 6DoF Sphere (`steelBallRun`)

Full 3D translation + full 3D tumble/rotation with spherical `cyclicAMI`:

```foam
// constant/fallingFrameDict
initialVelocity     ( 0 0 0 );
gravity             ( 0 -9.81 0 );
patches             ( sphere );
mass                0.510509;
freedom             ( 1 1 1 );      // Full 3D translation

rhoInf              1.204;
densityModel        rhoInf;

body
{
    origin            (0 0 0);
    momentOfInertia   (1.27627e-4 1.27627e-4 1.27627e-4);
    rotationFreedom   (1 1 1);      // Full 3D rotation
    initialOmega      (10.0 5.0 15.0); // 3-axis spin
    report            true;
}

// constant/dynamicMeshDict
libs                    ("libfreeBodyRotationalMotion.so");
dynamicFvMesh           dynamicMotionSolverFvMesh;
motionSolver            solidBody;
cellZone                rotatingZone;
solidBodyMotionFunction freeBodyRotationalMotion;
origin                  (0 0 0);
```

### 4.4 Template 4: Hydrodynamic Settling with Added Mass & Buoyancy (`uhlmann_sphere`)

Liquid or dense-fluid free settling where fluid density is comparable to body density ($\rho_p / \rho_f \sim \mathcal{O}(1)$):

```foam
// constant/fallingFrameDict
initialVelocity     ( 0 0 0 );
gravity             ( 0 -1.0 0 );       // Or 'acceleration ( 0 -1.0 0 );'
initialAcceleration ( 0 -0.25 0 );      // Prescribed initial release acceleration
patches             ( sphere );
mass                0.785398;           // True dry body mass rho_p * V [kg]
freedom             ( 1 1 1 );

includeBuoyancy     true;               // Reconstructs total pressure p = p_rgh + rho*g*h
addedMass           ( 0.2618 0.2618 0.2618 ); // Hydrodynamic added mass (0.5 * rho_f * V)

rhoInf              1.0;
densityModel        rhoInf;
gravityModel        constant;
groundInterrupt     off;

// constant/dynamicMeshDict
dynamicFvMesh       staticFvMesh;
```

---

## 5. Boundary Conditions & Solver Control Settings

### 5.1 `fallingInletVelocity` (`0/U`)

[`fallingInletVelocity`](../src/BCs/fallingInletVelocity/fallingInletVelocityFvPatchVectorField.H) (`libfallingInletVelocity.so`) operates in two modes:

1. **Shared-dict mode (recommended for coupled solver runs):** Omit `initialVelocity` and `acceleration` in the `0/U` patch entry. At runtime, the BC looks up `relativeVelocity` (or `-frameVelocity`) registered by the solver. At $t = 0$ when velocity is zero, inflow/outflow face testing uses `-frameAcceleration` (or `-initialAcceleration` / `-acceleration` / `-gravity` from `fallingFrameDict`).
2. **Inline prescribed-motion mode:** Supply `initialVelocity` or `acceleration` (and optional `maxFrameSpeed` or alias `terminalVelocity`) directly inside the `0/U` patch dictionary. This overrides `fallingFrameDict` and imposes $\mathbf{U}_{\mathrm{inlet}}(t) = -(\mathbf{u}_0 + \mathbf{a} t)$ (magnitude-clamped to `maxFrameSpeed`), bypassing dynamic aerodynamic coupling.

```foam
// 0/U
boundaryField
{
    bodyWall
    {
        type            movingWallVelocity;   // For rotating zones
        value           uniform (0 0 0);
    }
    inlet
    {
        type            fallingInletVelocity; // Shared-dict mode: couples with solver relativeVelocity
        value           uniform (0 0 0);
    }
    outlet
    {
        type            pressureInletOutletVelocity;
        value           $internalField;
    }
    masterAMI { type cyclicAMI; value $internalField; }
    slaveAMI  { type cyclicAMI; value $internalField; }
    farField  { type slip; }
}

// 0/p_rgh (incompressible solvers)
boundaryField
{
    bodyWall  { type fixedFluxPressure; value uniform 0; }
    inlet     { type fixedFluxPressure; value uniform 0; }
    outlet    { type fixedValue; value uniform 0; }
    masterAMI { type cyclicAMI; value $internalField; }
    slaveAMI  { type cyclicAMI; value $internalField; }
    farField  { type zeroGradient; }
}
```

### 5.2 Compressible & Local Time-Stepping (LTS) Controls

- **`freeBodyRhoCentralFoam` (`system/fvSchemes`)**: Accepts `fluxScheme` (`Kurganov` [default] or `Tadmor`).
- **Local Time Stepping (all solvers)**: When `ddtSchemes { default localEuler; }` is set in `system/fvSchemes`, `setRDeltaT.H` reads `maxCo` (default `0.8` in PIMPLE solvers, `controlDict.maxCo` in `rhoCentral`), `rDeltaTSmoothingCoeff` (`0.02`), `rDeltaTDampingCoeff` (`1.0`), and `maxDeltaT` (`GREAT`) from `PIMPLE` in `system/fvSolution` (or `controlDict` in `freeBodyRhoCentralFoam`).

