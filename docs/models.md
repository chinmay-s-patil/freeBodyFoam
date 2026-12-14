# Physical Formulations & Governing Equations

Mathematical models, reference frame transformations, atmospheric/force submodels, and 6DoF coupled dynamical formulations implemented in `freeBodyFoam`.

---

## 1. Non-Inertial Reference Frame Formulation

Traditional numerical modeling of atmospheric free-fall and projectile trajectories across kilometers of descent requires either dynamic mesh motion (moving mesh domain over vast distances) or adaptive grid translation. `freeBodyFoam` adopts a **body-fixed accelerating reference frame** where the body remains centered in the computational mesh while fluid accelerations and body-force terms model the trajectory.

### 1.1 Coordinate Frame Definitions

* **Inertial World Frame** ($\mathcal{F}_I$):  
  Stationary coordinate system with planetary gravity $\mathbf{g}$ (default $\mathbf{g}_0 = (0, -9.81, 0)\text{ m/s}^2$):

  $\mathcal{F}_I = \{\mathbf{O}_I; \hat{\mathbf{e}}_x, \hat{\mathbf{e}}_y, \hat{\mathbf{e}}_z\}$

* **Body-Fixed Reference Frame** ($\mathcal{F}_B$):  
  Translating frame with velocity $\mathbf{V}_{\mathrm{frame}}(t)$ and acceleration $\mathbf{a}_{\mathrm{frame}}(t) = d\mathbf{V}_{\mathrm{frame}}/dt$:

  $\mathcal{F}_B = \{\mathbf{O}_B; \hat{\mathbf{b}}_1, \hat{\mathbf{b}}_2, \hat{\mathbf{b}}_3\}$

### 1.2 Velocity and Acceleration Transformations

For a fluid particle at position $\mathbf{r}$ relative to the body origin $\mathbf{O}_B$:

$$
\mathbf{U}_I = \mathbf{V}_{\mathrm{frame}} + \mathbf{U}
$$

where $\mathbf{U}$ is the fluid velocity relative to the accelerating frame. Taking the material derivative:

$$
\left(\frac{D\mathbf{U}_I}{Dt}\right)_I = \mathbf{a}_{\mathrm{frame}} + \left(\frac{D\mathbf{U}}{Dt}\right)_B + 2\mathbf{\Omega}_{\mathrm{frame}} \times \mathbf{U} + \mathbf{\Omega}_{\mathrm{frame}} \times (\mathbf{\Omega}_{\mathrm{frame}} \times \mathbf{r}) + \frac{d\mathbf{\Omega}_{\mathrm{frame}}}{dt} \times \mathbf{r}
$$

In `freeBodyFoam`, the primary reference frame translates without domain rotation ($\mathbf{\Omega}_{\mathrm{frame}} = \mathbf{0}$), while body tumbling and spin are handled via dynamic mesh sliding interfaces (`cyclicAMI` with `rotatingZone`) or solid-body rotation functions. Consequently, the apparent acceleration simplifies to:

$$
\left(\frac{D\mathbf{U}_I}{Dt}\right)_I = \left(\frac{D\mathbf{U}}{Dt}\right)_B + \mathbf{a}_{\mathrm{frame}}
$$

### 1.3 Predictor-Corrector Frame Integration

All four solvers advance the translational frame state via a semi-implicit $\mathcal{O}(\Delta t^2)$ predictor-corrector scheme ([`predictFallingFrameMotion.H`](../src/solvers/shared/predictFallingFrameMotion.H) and [`correctFallingFrameMotion.H`](../src/solvers/shared/correctFallingFrameMotion.H)):

1. **Predictor Step** (before solving fluid equations):
   $$\mathbf{V}_{\mathrm{pred}} = \mathbf{V}^n + \mathbf{a}^n \Delta t, \qquad z_{\mathrm{pred}} = z^n + V_{\mathrm{up}}^n \Delta t, \qquad V_{\mathrm{up}} = -\mathbf{V} \cdot \hat{\mathbf{g}}$$
   Updates `fluidDensity`, `gravity`, `meanFlowVelocity`, `relativeVelocity`, `fallingFrameForce`, $gh$/$gh_f$/$p_{\mathrm{rgh}}$ (incompressible), and velocity boundary conditions.
2. **Fluid Solve**: Solves the coupled Navier-Stokes (and energy, if compressible) equations using $\mathbf{V}_{\mathrm{pred}}$.
3. **Corrector Step** (after converged fluid solve):
   Evaluates $\mathbf{F}_{\mathrm{aero}}^{n+1}$ and $\mathbf{F}_{\mathrm{ext}}^{n+1}$, computes $\mathbf{a}^{n+1}$ (with optional added-mass stabilization and directional freedom mask), and updates velocity and altitude via trapezoidal integration:
   $$\mathbf{V}^{n+1} = \mathbf{V}^n + \frac{1}{2}\left(\mathbf{a}^n + \mathbf{a}^{n+1}\right)\Delta t, \qquad z^{n+1} = z^n + \frac{1}{2}\left(V_{\mathrm{up}}^n + V_{\mathrm{up}}^{n+1}\right)\Delta t$$

---

## 2. Fluid Governing Equations

### 2.1 Incompressible Momentum Transport (`freeBodyPimpleFoam`, `freeBody6DoFPimpleFoam`)

Substituting into the Navier-Stokes equations introduces the d'Alembert fictitious body force $\mathbf{S}_U = -\mathbf{a}_{\mathrm{frame}}$:

$$
\frac{\partial \mathbf{U}}{\partial t} + \nabla \cdot (\mathbf{U} \mathbf{U}) - \nabla \cdot (\nu_{\mathrm{eff}} \nabla \mathbf{U}) = -\frac{1}{\rho_f} \nabla p + \mathbf{g} - \mathbf{a}_{\mathrm{frame}}
$$

In free-fall where planetary gravity drives the descent, the effective net body acceleration is $\mathbf{f}_{\mathrm{frame}} = \mathbf{g} - \mathbf{a}_{\mathrm{frame}}$.

### 2.2 Hydrostatic-Reduced Pressure Formulation ($p_{\mathrm{rgh}}$) & Buoyancy

When integrating surface forces on an asymmetric or rotating body, the uniform net frame acceleration field $\mathbf{f}_{\mathrm{frame}} = \mathbf{g} - \mathbf{a}_{\mathrm{frame}}$ induces an apparent hydrostatic gradient $\nabla p_{\mathrm{hydro}} = \rho_f \mathbf{f}_{\mathrm{frame}}$. 

Both incompressible solvers decompose total kinematic pressure into hydrostatic-reduced kinematic pressure $p_{\mathrm{rgh}}$:

$$
p_{\mathrm{rgh}} = p - \rho_f (\mathbf{f}_{\mathrm{frame}} \cdot \mathbf{r}) \quad \text{(in kinematic units, } gh = \mathbf{f}_{\mathrm{frame}} \cdot \mathbf{r}\text{)}
$$

$$
\nabla p = \nabla p_{\mathrm{rgh}} + \rho_f \mathbf{f}_{\mathrm{frame}}
$$

Substituting into the momentum equation yields:

$$
\frac{\partial \mathbf{U}}{\partial t} + \nabla \cdot (\mathbf{U} \mathbf{U}) - \nabla \cdot (\nu_{\mathrm{eff}} \nabla \mathbf{U}) = -\frac{1}{\rho_f} \nabla p_{\mathrm{rgh}}
$$

Whenever `fallingFrameForce` ($\mathbf{f}_{\mathrm{frame}}$) or the mesh geometry changes during a time step, `p_rgh` is shifted consistently via $p_{\mathrm{rgh}} \leftarrow p_{\mathrm{rgh}} + gh_{\mathrm{old}} - gh$, and total pressure $p = p_{\mathrm{rgh}} + gh$ is reconstructed at the end of the step.

> [!NOTE]
> **Hydrostatic Pressure, Buoyancy Formulations, and Weight Configuration:**
> 1. **Default Mode (`includeBuoyancy true`)**: By default in the incompressible solvers, `includeBuoyancy` defaults to `true`. The solver reconstructs total face pressure $p_{\mathrm{face}} = p_{\mathrm{rgh}} + gh$ (`fallingFrameDict.getOrDefault<bool>("includeBuoyancy", true)`) multiplied by $\rho_{\mathrm{atm}}$ over the body patches. This directly integrates Archimedean hydrostatic buoyancy ($\rho_f V_{\mathrm{body}} \mathbf{g}$) and apparent buoyancy ($\rho_f V_{\mathrm{body}} \mathbf{a}_{\mathrm{frame}}$) into $\mathbf{F}_{\mathrm{aero}}$, coupling with the actual body dry mass $m = \rho_p V_{\mathrm{body}}$ and any specified added mass $\mathbf{M}_{\mathrm{added}}$. In hydrodynamic and dense fluid regimes (such as `theRodDrop-Denser` with $\rho_f = 300\text{ kg/m}^3$ or the Uhlmann & Dušek 2014 benchmark where buoyancy accounts for $\approx 67\%$ of weight), buoyancy is captured directly and force coefficients extracted from total surface traction (e.g. $C_D = 0.3452$ in `theRodDrop-Denser`) include this buoyancy contribution.
> 2. **Reduced Aerodynamic Mode (`includeBuoyancy false`)**: Setting `includeBuoyancy false` switches integration to $p_{\mathrm{rgh}}$ alone, omitting hydrostatic and apparent buoyancy from $\mathbf{F}_{\mathrm{aero}}$. In atmospheric descent where $\rho_f / \rho_{\mathrm{body}} \ll 1$ (e.g. air at $1.2\text{ kg/m}^3$ vs. steel at $7800\text{ kg/m}^3$ or polyester at $1380\text{ kg/m}^3$, ratio $\le 0.09\%$), this buoyancy omission is physically negligible. In dense fluids with `includeBuoyancy false`, body mass must either represent an artificial non-buoyant test body or be configured using the effective submerged weight $(\rho_p - \rho_f) V_{\mathrm{body}} \mathbf{g}$.
> 3. **Hydrostatic Moments**: The hydrostatic torque about the rotation center (hub) is $\mathbf{M}_{\mathrm{hydro}} = (\mathbf{r}_{\mathrm{CB}} - \mathbf{r}_{\mathrm{hub}}) \times \rho_f V_{\mathrm{body}} \mathbf{f}_{\mathrm{frame}}$. With `includeBuoyancy true` (default), hydrostatic moments are naturally captured when the hub does not coincide with the body's center of buoyancy ($\mathbf{r}_{\mathrm{hub}} \ne \mathbf{r}_{\mathrm{CB}}$). When `includeBuoyancy false` is used, eliminating this term via $p_{\mathrm{rgh}}$ is strictly physical only when the hub coincides with the center of buoyancy ($\mathbf{r}_{\mathrm{hub}} = \mathbf{r}_{\mathrm{CB}}$) or for homogeneous bodies where center of mass equals center of buoyancy.

### 2.3 Compressible Formulations (`freeBodyRhoPimpleFoam`, `freeBodyRhoCentralFoam`)

For compressible, transonic, and supersonic descent, density varies with pressure and temperature via the thermophysical equation of state. The continuity, momentum, and energy equations include the non-inertial body force $\mathbf{f}_{\mathrm{frame}} = \mathbf{g} - \mathbf{a}_{\mathrm{frame}}$ and its work rate:

$$
\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho \mathbf{U}) = 0
$$

$$
\frac{\partial (\rho \mathbf{U})}{\partial t} + \nabla \cdot (\rho \mathbf{U} \mathbf{U}) + \nabla p - \nabla \cdot \boldsymbol{\tau} = \rho \mathbf{f}_{\mathrm{frame}}
$$

$$
\frac{\partial (\rho E)}{\partial t} + \nabla \cdot (\mathbf{U} (\rho E + p)) - \nabla \cdot (\boldsymbol{\tau} \cdot \mathbf{U}) + \nabla \cdot \mathbf{q} = \rho \mathbf{f}_{\mathrm{frame}} \cdot \mathbf{U}
$$

where $E = e + \frac{1}{2}|\mathbf{U}|^2$. Surface forces are integrated directly using static pressure $p$ [Pa] and `turbulence->devRhoReff()`.

* **`freeBodyRhoPimpleFoam` (Pressure-Based PIMPLE)**: Solves sensible enthalpy/internal energy (`EEqn.H` with work source $\rho (\mathbf{U} \cdot \mathbf{f}_{\mathrm{frame}})$) and supports both standard (`pEqn.H`) and consistent (`pcEqn.H`) pressure-velocity coupling. Tracks peak cell Mach number `maxLocalMachNumber` and supports static or dynamic `machRegime` switching (`subsonic`, `transonic`, `auto` at `machCutOff`).
* **`freeBodyRhoCentralFoam` (Density-Based Central-Upwind)**: Uses Kurganov-Tadmor (`fluxScheme Kurganov`, default) or Tadmor (`fluxScheme Tadmor`) central-upwind flux splitting with explicit convective step followed by viscous diffusion correction when `!inviscid`.

---

## 3. Environmental Models & Boundary Conditions

### 3.1 Altitude-Dependent Atmosphere & Gravity Models

When `densityModel` or `gravityModel` is set to `altitudeBased` in `constant/fallingFrameDict`, ambient reference density and gravitational acceleration vary with effective altitude $\Delta z = \max(z - z_{\mathrm{ground}}, 0)$:

$$
\rho_{\mathrm{atm}}(z) = \rho_{\mathrm{inf}} \exp\left(-\frac{\Delta z}{H_s}\right), \qquad \mathbf{g}(z) = \mathbf{g}_0 \left(\frac{R_E}{R_E + \Delta z}\right)^2
$$

where $H_s$ is `scaleHeight` (default `8400 m`) and $R_p$ is `planetaryRadius` (default `6.371e6 m`; alias `earthRadius`). In compressible solvers, flow density comes from the thermodynamic EoS while `fluidDensity` tracks the barometric reference for diagnostics.

### 3.2 Mean Atmospheric Flow (`meanFlowModel`)

Ambient wind $\mathbf{U}_{\mathrm{mean}}(z)$ defines the freestream velocity relative to the falling body:

$$
\mathbf{U}_{\mathrm{rel}}(t) = \mathbf{U}_{\mathrm{mean}}(z(t)) - \mathbf{V}_{\mathrm{frame}}(t)
$$

Three runtime-selectable models are compiled in `libfreeFallingModels.so`:
* **`constant`**: $\mathbf{U}_{\mathrm{mean}}(z) = \mathbf{U}_{\mathrm{ref}}$
* **`powerLaw`** *(experimental)*: $\mathbf{U}_{\mathrm{mean}}(z) = \mathbf{U}_{\mathrm{ref}} \left(\frac{z - z_0}{z_{\mathrm{ref}} - z_0}\right)^\alpha$ for $z > z_0$ ($\mathbf{0}$ for $z \le z_0$)
* **`tabulated`** *(experimental)*: Piecewise linear vector interpolation over altitude `(z (Ux Uy Uz))` pairs (sorted automatically and clamped outside table bounds).

### 3.3 Boundary Condition: `fallingInletVelocity`

At the domain outer boundaries, [`fallingInletVelocity`](../src/BCs/fallingInletVelocity/fallingInletVelocityFvPatchVectorField.H) couples with the solver's registered `relativeVelocity` (falling back to `-frameVelocity` if absent):

$$
\mathbf{U}_{\mathrm{inlet}}(t) = \mathbf{U}_{\mathrm{rel}}(t) = \mathbf{U}_{\mathrm{mean}}(z(t)) - \mathbf{V}_{\mathrm{frame}}(t)
$$

In **inline prescribed-motion mode** (when `u0` or `acceleration` is placed directly inside the `0/U` patch entry), it evaluates $\mathbf{U}_{\mathrm{inlet}}(t) = -(\mathbf{u}_0 + \mathbf{a} t)$, clamped in magnitude to `maxFrameSpeed`.

#### Directional Inflow/Outflow Switching

To prevent artificial wake reflections at domain boundaries, each face evaluates the directional flux test using $\mathbf{U}_{\mathrm{test}} = \mathbf{U}_{\mathrm{inlet}}$ (or $-\mathbf{a}_{\mathrm{frame}}$ at $t = 0$ when $|\mathbf{U}_{\mathrm{inlet}}| < \text{SMALL}$):

$$
\phi_{\mathrm{test}} = \mathbf{S}_f \cdot \mathbf{U}_{\mathrm{test}}, \qquad \text{tol} = 10^{-6} |\mathbf{S}_f| |\mathbf{U}_{\mathrm{test}}|
$$

* **Inflow Faces** ($\mathbf{S}_f \cdot \mathbf{U}_{\mathrm{test}} < -\text{tol}$): Dirichlet condition $\mathbf{U} = \mathbf{U}_{\mathrm{inlet}}(t)$.
* **Outflow / Parallel Faces** ($\mathbf{S}_f \cdot \mathbf{U}_{\mathrm{test}} \ge -\text{tol}$): Zero-gradient Neumann condition ($\nabla_{\mathbf{n}} \mathbf{U} = \mathbf{0}$).

---

## 4. 6DoF Kinematics, External Forces & Rotational Dynamics

In [`freeBody6DoFPimpleFoam`](../src/solvers/freeBody6DoFPimpleFoam/freeBody6DoFPimpleFoam.C), the body kinematics comprise 3 translational degrees of freedom and 3 rotational degrees of freedom.

### 4.1 Translational Dynamics & Added Mass

For each Cartesian component $d \in \{x, y, z\}$, Newton's second law with directional hydrodynamic added mass $m_{a,d}$ and translational freedom mask $M_{\mathrm{trans},d} \in \{0, 1\}$ gives:

$$
a_{\mathrm{frame}, d}^{n+1} = M_{\mathrm{trans}, d} \cdot \frac{m_{\mathrm{body}} g_d + F_{\mathrm{aero}, d}^{n+1} + F_{\mathrm{ext}, d}^{n+1} + m_{a, d} a_{\mathrm{frame}, d}^n}{m_{\mathrm{body}} + m_{a, d}}
$$

where the fluid force over body boundary patches $\mathcal{S}_{\mathrm{body}}$ (using OpenFOAM face area vector $\mathbf{S}_f$ directed outward from the fluid mesh into the body wall) is:

$$
\mathbf{F}_{\mathrm{aero}} = \sum_{\mathrm{patches}} \sum_{f} \rho_f \left( p_{\mathrm{face}, f} \mathbf{S}_f + \boldsymbol{\tau}_{\mathrm{dev}, f} \cdot \mathbf{S}_f \right) \quad \text{(incompressible)}, \qquad p_{\mathrm{face}} = \begin{cases} p_{\mathrm{rgh}} + gh & \text{if } \texttt{includeBuoyancy} = \text{true} \\ p_{\mathrm{rgh}} & \text{if } \texttt{includeBuoyancy} = \text{false} \end{cases}
$$

(In compressible solvers, static pressure $p_f$ [Pa] and $\boldsymbol{\tau}_{\mathrm{dev},f}$ from `devRhoReff()` are integrated directly without multiplying by $\rho_f$.)

### 4.2 External Forces & Moments (`externalForces`, experimental)

Active non-aerodynamic loads (`constantForce`, `tabulatedForce`, global `thrust`, and body-fixed `6DoFThrust`) are summed into `bodyLoad` ($\mathbf{F}_{\mathrm{ext}}, \mathbf{M}_{\mathrm{ext}}$). For `6DoFThrust`, thrust vector $\mathbf{F}_b$ and lever arm $\mathbf{r}_b$ rotate with the body quaternion $\mathbf{q}$:

$$
\mathbf{F}_{\mathrm{global}} = \mathbf{q} \mathbf{F}_b \mathbf{q}^{-1}, \qquad \mathbf{r}_{\mathrm{global}} = \mathbf{q} \mathbf{r}_b \mathbf{q}^{-1}, \qquad \mathbf{M}_{\mathrm{global}} = \mathbf{r}_{\mathrm{global}} \times \mathbf{F}_{\mathrm{global}}
$$

### 4.3 Rotational Dynamics (Euler-Poinsot Equations)

In the body-fixed frame, rotational motion is governed by Euler's equations using effective inertia $\mathbf{J}_{b,\mathrm{eff}} = \mathbf{J}_b + \mathrm{diag}(\mathbf{I}_a)$ (where $\mathbf{J}_b$ may include `meshTiltAngleDeg` / `meshTiltOrientation` pre-rotation or a full `inertiaTensor`, and $\mathbf{I}_a$ is `addedMomentOfInertia` / `addedInertiaPrincipal`):

$$
\mathbf{J}_{b,\mathrm{eff}} \frac{d\boldsymbol{\omega}_b}{dt} + \boldsymbol{\omega}_b \times (\mathbf{J}_{b,\mathrm{eff}} \boldsymbol{\omega}_b) = \mathbf{M}_b
$$

where the net body-frame torque $\mathbf{M}_b$ applies the rotational freedom mask $\mathbf{M}_{\mathrm{rot}}$, linear rotational damping $\mathbf{c}_{\mathrm{damp}}$, and explicit added-inertia stabilization:

$$
\mathbf{M}_{\mathrm{aero}} = \sum_{\mathrm{patches}} \sum_{f} (\mathbf{r}_f - \mathbf{r}_{\mathrm{hub}}) \times \left(\mathbf{dF}_{p,f} + \mathbf{dF}_{v,f}\right)
$$

$$
\mathbf{M}_b = \mathbf{M}_{\mathrm{rot}} \odot \left[ \mathbf{R}^T \left(\mathbf{M}_{\mathrm{aero}} + \mathbf{M}_{\mathrm{ext}}\right) \right] - \mathbf{M}_{\mathrm{rot}} \odot (\mathbf{c}_{\mathrm{damp}} \odot \boldsymbol{\omega}_b^n) + \mathbf{I}_a \odot \boldsymbol{\alpha}_{\mathrm{old}}
$$

Euler's equations for $\boldsymbol{\omega}_b$ are integrated with explicit 4th-order Runge-Kutta (RK4) and masked by $\mathbf{M}_{\mathrm{rot}}$.

### 4.4 Quaternion Attitude Kinematics

Body attitude is tracked using unit quaternions $\mathbf{q} = (w, x, y, z)$ to avoid gimbal lock:

$$
\frac{d\mathbf{q}}{dt} = \frac{1}{2} \mathbf{q} \otimes \begin{pmatrix} 0 \\ \boldsymbol{\omega}_b \end{pmatrix}
$$

At each time step $\Delta t$, the orientation quaternion is predicted using $\boldsymbol{\omega}_b^n$ (before mesh motion) and corrected from $\mathbf{q}^n$ using $\boldsymbol{\omega}_b^{n+1}$ via the exponential Rodrigues map:

$$
\Delta \mathbf{q} = \left( \cos\left(\frac{|\boldsymbol{\omega}_b|\Delta t}{2}\right), \; \frac{\boldsymbol{\omega}_b}{|\boldsymbol{\omega}_b|} \sin\left(\frac{|\boldsymbol{\omega}_b|\Delta t}{2}\right) \right), \qquad \mathbf{q}^{n+1} = \frac{\mathbf{q}^n \otimes \Delta \mathbf{q}}{\|\mathbf{q}^n \otimes \Delta \mathbf{q}\|}
$$

The rotation matrix $\mathbf{R}(\mathbf{q}) \in SO(3)$ transforms vectors between body and world frames:

$$
\mathbf{R}(\mathbf{q}) = \begin{bmatrix}
1 - 2(y^2 + z^2) & 2(xy - wz) & 2(xz + wy) \\
2(xy + wz) & 1 - 2(x^2 + z^2) & 2(yz - wx) \\
2(xz - wy) & 2(yz + wx) & 1 - 2(x^2 + y^2)
\end{bmatrix}
$$

---

## 5. Sliding Mesh Coupling (`cyclicAMI` & `rotatingZone`)

For rotating bodies (`rodRoller`, `steelBallRun`, `thinDisk2mm`), `freeBodyFoam` utilizes Arbitrary Mesh Interface (`cyclicAMI`) coupling:
1. **Dynamic Mesh Zone (`rotatingZone`)**: Surrounds the body and undergoes rigid-body rotation driven by [`libfreeBodyRotationalMotion.so`](../src/motion/freeBodyRotationalMotion/freeBodyRotationalMotion.H).
2. **Stationary Far-Field Domain**: Discretizes the external computational domain.
3. **AMI Interface**: Interpolates fluxes conservatively across non-conformal faces:

$$
\phi_{\mathrm{target}} = \sum_j w_{ij} \phi_{\mathrm{source}, j}, \quad \sum_j w_{ij} = 1
$$

### Alternative Standalone Single-Axis Motion (`sixDoFRotatingMotion`)

[`sixDoFRotatingMotion`](../src/motion/sixDoFRotatingMotion/sixDoFRotatingMotion.H) (`libsixDoFRotatingMotion.so`, tested in the private `propFall` suite and unvalidated in the public benchmark suite) provides an independent single-axis rotational `solidBodyMotionFunction` that evaluates aerodynamic torque about `axis` via OpenFOAM's `forces` functionObject and integrates:

$$
\omega^{n+1} = \frac{\omega^n + (\tau_{\mathrm{aero}} / I)\Delta t}{1 + (c_{\mathrm{damp}}/I)\Delta t}, \qquad \theta^{n+1} = \theta^n + \omega^{n+1}\Delta t
$$

---

## 6. Diagnostics, Terminal State Detection & Stopping Criteria

* **Normalized Velocity Field (`magUStar`)**: Computed at every step as $|\mathbf{U}| / \max(|\mathbf{V}_{\mathrm{frame}}|, 1.0)$ for non-dimensional flow visualization.
* **Incompressible Mach Diagnostic**: Estimates speed of sound $a_{\mathrm{sound}} = \sqrt{\gamma p_{\mathrm{atm}} / \rho_{\mathrm{atm}}}$ where $p_{\mathrm{atm}} = p_0 (\rho_{\mathrm{atm}} / \rho_{\mathrm{inf}})$ and emits a compressibility warning if $Ma = |\mathbf{U}_{\mathrm{rel}}| / a_{\mathrm{sound}} > 0.3$.
* **Natural Terminal Velocity Ring Buffer**: Tracks the last $N = \texttt{terminalVelocitySamples}$ steps; triggers `terminalVelocityWrite` (and optional `terminalVelocityStop`) when $\|\bar{\mathbf{a}}\| < \texttt{terminalAccelerationTolerance}$ and $(\max |\mathbf{V}| - \min |\mathbf{V}|) < \texttt{terminalVelocityTolerance}$.
* **Ground Impact Interrupt (`groundInterrupt`)**: Saves fields immediately and stops cleanly when $z \le z_{\mathrm{ground}}$.

