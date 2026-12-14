/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Chinmay S. Patil
-------------------------------------------------------------------------------
License
    This file is part of freeBodyFoam.
    SPDX-License-Identifier: GPL-3.0-or-later

    freeBodyFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    freeBodyFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with freeBodyFoam.  If not, see <http://www.gnu.org/licenses/>.

Application
    writeFFDict

Description
    Utility to generate a constant/fallingFrameDict dictionary file for
    freeBodyFoam cases with full high-accuracy defaults and comments.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "OFstream.H"
#include "freeBodyFoamVersion.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "freeBodyFoam v" FREEBODYFOAM_VERSION "\n"
        "Generate a constant/fallingFrameDict file for freeBodyFoam simulations."
    );

    argList args(argc, argv);

    Info<< "freeBodyFoam v" << FREEBODYFOAM_VERSION << endl;

    fileName casePath = args.path();
    fileName dictPath = casePath / "constant" / "fallingFrameDict";

    Info<< "Writing fallingFrameDict to " << dictPath << endl;

    mkDir(casePath / "constant");

    OFstream os(dictPath);

    if (!os.good())
    {
        FatalErrorInFunction
            << "Cannot open file " << dictPath << " for writing"
            << exit(FatalError);
    }

    os  << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
        << "| =========                 |                                                 |\n"
        << "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
        << "|  \\\\    /   O peration     | Version:  v2412                                 |\n"
        << "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n"
        << "|    \\\\/     M anipulation  |                                                 |\n"
        << "\\*---------------------------------------------------------------------------*/\n"
        << "FoamFile\n"
        << "{\n"
        << "    version     2.0;\n"
        << "    format      ascii;\n"
        << "    class       dictionary;\n"
        << "    location    \"constant\";\n"
        << "    object      fallingFrameDict;\n"
        << "}\n"
        << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 1. Initial State, Mass Properties & Hydrodynamic Coupling\n"
        << "// -----------------------------------------------------------------------------\n"
        << "initialVelocity     ( 0 0 0 );          // Initial frame velocity [m/s] (alias: u0)\n"
        << "gravity             ( 0 -9.81 0 );      // Gravity acceleration vector [m/s^2] (alias: acceleration)\n"
        << "// initialAcceleration ( 0 -9.81 0 );   // Optional t=0 acceleration override [m/s^2] (useful for hydrodynamic release)\n"
        << "freedom             ( 0 1 0 );          // Translational mask: (0 1 0) for 1D drop, (1 1 1) for 3D (6DoF default: (1 1 1))\n"
        << "mass                98018;              // Dry body mass [kg] (must be > 0)\n"
        << "addedMass           ( 0 0 0 );          // Directional hydrodynamic added mass (ma_x ma_y ma_z) [kg]\n"
        << "includeBuoyancy     on;                 // Incompressible only: reconstruct total pressure p = p_rgh + rho*(g - a).r (on/off)\n"
        << "patches             ( sphere );         // Wall patch(es), regexes, or patch groups for force/moment integration\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 2. High-Fidelity Atmospheric, Gravity & Reference Gas Models\n"
        << "// -----------------------------------------------------------------------------\n"
        << "rhoInf              1.204;              // Reference fluid density [kg/m^3] (must be > 0)\n"
        << "densityModel        altitudeBased;      // Density variation with altitude (options: rhoInf, altitudeBased)\n"
        << "scaleHeight         8400.0;             // Atmospheric scale height H_s [m] for densityModel altitudeBased\n"
        << "gravityModel        altitudeBased;      // Gravity variation g(z) with altitude (options: constant, altitudeBased)\n"
        << "planetaryRadius     6371000.0;          // Planetary radius R_p [m] for gravityModel altitudeBased (alias: earthRadius)\n"
        << "gamma               1.4;                // Ratio of specific heats (incompressible diagnostic speed of sound / Mach)\n"
        << "groundPressure      101325.0;           // Ground reference pressure [Pa] (incompressible diagnostics; alias: seaLevelPressure)\n"
        << "speedOfSound        343.0;              // Fallback reference speed of sound [m/s] (compressible solvers)\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 3. Trajectory & Ground Collision Controls\n"
        << "// -----------------------------------------------------------------------------\n"
        << "initialAltitude     10000;              // Drop start altitude [m] (e.g. 10 km)\n"
        << "groundAltitude      0;                  // Target ground / zero-datum altitude [m]\n"
        << "groundInterrupt     on;                 // Automatically write fields & stop at ground impact (options: on, off)\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 4. Natural Terminal Velocity & Autosave Toggles\n"
        << "// -----------------------------------------------------------------------------\n"
        << "terminalAccelerationTolerance  1e-3;    // Mean acceleration magnitude threshold for steady state [m/s^2]\n"
        << "terminalVelocityTolerance      1e-3;    // Speed spread (max|V| - min|V|) tolerance over sampling window [m/s]\n"
        << "terminalVelocitySamples        20;      // Number of timesteps in moving ring buffer (clamped >= 2)\n"
        << "terminalVelocityWrite          on;      // Force-save 3D fields when terminal velocity is reached (options: on, off)\n"
        << "terminalVelocityStop           off;     // Set 'on' to stop run on terminal velocity, or 'off' to continue\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 5. Mach Regime & Dynamic Transonic Controls (freeBodyRhoPimpleFoam)\n"
        << "// -----------------------------------------------------------------------------\n"
        << "machRegime          auto;               // Mode: subsonic (off), transonic (on), auto (auto switch/stop)\n"
        << "machCutOff          0.7;                // Peak local Mach threshold for auto trigger (alias: machRegimeSwitchCutOff)\n"
        << "machAction          switch;             // Auto-mode action: 'switch' (enable transonic) or 'stop' (halt run) (alias: machRegimeAction)\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 6. 6DoF Rotational Body Properties (freeBody6DoFPimpleFoam)\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// Uncomment this subdictionary when running freeBody6DoFPimpleFoam.\n"
        << "/*\n"
        << "body                                    // Legacy alias: rotor\n"
        << "{\n"
        << "    origin                  ( 0 0 0 );  // Center of mass / rotation pivot [m] (alias: hubOrigin)\n"
        << "    momentOfInertia         ( 1 1 1 );  // Principal moments of inertia (Ixx Iyy Izz) [kg.m^2] (alias: inertiaPrincipal)\n"
        << "    addedMomentOfInertia    ( 0 0 0 );  // Principal hydrodynamic added inertia (Ia_xx Ia_yy Ia_zz) [kg.m^2]\n"
        << "    rotationFreedom         ( 1 1 1 );  // Rotational freedom mask (roll pitch yaw) in {0, 1}^3\n"
        << "    initialOmega            ( 0 0 0 );  // Initial angular velocity in body principal frame [rad/s]\n"
        << "    initialAxis             ( 1 0 0 );  // Initial attitude rotation axis\n"
        << "    initialAngleDeg         0.0;        // Initial attitude angle about initialAxis [deg]\n"
        << "    // initialOrientation   ( 1 0 0  0 1 0  0 0 1 );  // Optional 3x3 body->world tensor (overrides initialAngleDeg)\n"
        << "    // meshTiltAngleDeg     0.0;        // Optional pre-tilt angle [deg] rotating momentOfInertia into mesh frame\n"
        << "    // meshTiltAxis         ( 1 0 0 );  // Axis for meshTiltAngleDeg\n"
        << "    // meshTiltOrientation  ( 1 0 0  0 1 0  0 0 1 );  // Explicit pre-tilt rotation tensor\n"
        << "    // inertiaTensor        ( 1 0 0  0 1 0  0 0 1 );  // Explicit full 3x3 inertia tensor [kg.m^2] in mesh frame\n"
        << "    damping                 ( 0 0 0 );  // Linear rotational aerodynamic damping [N.m.s/rad]\n"
        << "    report                  on;         // Print angular velocity, Euler angles, and moments to console (on/off)\n"
        << "}\n"
        << "*/\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 7. Atmospheric Mean Flow Profile (constant, powerLaw, tabulated)\n"
        << "// -----------------------------------------------------------------------------\n"
        << "meanFlow\n"
        << "{\n"
        << "    model               tabulated;      // Mean flow model (options: constant, powerLaw, tabulated)\n"
        << "    table\n"
        << "    (\n"
        << "        (     0.0       (  5.0  0.0  0.0 ) )   // 5 m/s wind at ground level (z = 0 m)\n"
        << "        (  1000.0       ( 12.0  0.0  0.0 ) )   // 12 m/s wind at 1 km altitude\n"
        << "        (  5000.0       ( 25.0  0.0  0.0 ) )   // 25 m/s wind at 5 km altitude\n"
        << "        ( 10000.0       ( 40.0  0.0  0.0 ) )   // 40 m/s jet stream at 10 km altitude\n"
        << "    );\n\n"
        << "    // Alternative: constant uniform wind\n"
        << "    // model            constant;\n"
        << "    // velocity         ( 0 0 0 );\n\n"
        << "    // Alternative: atmospheric boundary-layer power-law shear\n"
        << "    // model            powerLaw;\n"
        << "    // groundHeight     0.0;\n"
        << "    // referenceHeight  10.0;\n"
        << "    // referenceVelocity ( 8.0 0.0 0.0 );\n"
        << "    // exponent         0.14;\n"
        << "}\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 8. External Forces & Propulsion (constantForce, thrust, tabulatedForce, 6DoFThrust)\n"
        << "// -----------------------------------------------------------------------------\n"
        << "externalForces\n"
        << "{\n"
        << "    enabled         no;                 // Master switch for external forces (yes/no)\n\n"
        << "    forces\n"
        << "    {\n"
        << "        booster\n"
        << "        {\n"
        << "            type              thrust;         // Global-frame thrust\n"
        << "            active            yes;\n"
        << "            direction         ( 0 1 0 );      // Thrust direction in global coordinates\n"
        << "            magnitude         1200;           // Thrust magnitude [N]\n"
        << "            startTime         0.0;            // Ignition time [s]\n"
        << "            endTime           4.0;            // Shutdown time [s]\n"
        << "            applicationPoint  ( 0 0 0 );      // Lever arm from CoM in global coordinates [m]\n"
        << "        }\n\n"
        << "        /*\n"
        << "        rocketThrust\n"
        << "        {\n"
        << "            type              6DoFThrust;     // Body-fixed thrust rotated by attitude quaternion (alias: sixDoFThrust)\n"
        << "            active            yes;\n"
        << "            direction         ( 1 0 0 );      // Thrust direction in body-fixed coordinates\n"
        << "            magnitude         1200;           // Thrust magnitude [N]\n"
        << "            startTime         0.0;\n"
        << "            endTime           4.0;\n"
        << "            applicationPoint  ( -0.45 0 0 );  // Lever arm from CoM in body-fixed coordinates [m]\n"
        << "        }\n\n"
        << "        steadyPull\n"
        << "        {\n"
        << "            type              constantForce;  // Constant global-frame force [N]\n"
        << "            active            yes;\n"
        << "            force             ( 10 0 0 );\n"
        << "            applicationPoint  ( 0 0 0 );\n"
        << "        }\n\n"
        << "        scheduledForce\n"
        << "        {\n"
        << "            type              tabulatedForce; // Time-interpolated global force (time (Fx Fy Fz))\n"
        << "            active            yes;\n"
        << "            interpolation     linear;\n"
        << "            outOfRange        zero;           // Behavior outside table bounds: zero, hold, or clamp\n"
        << "            applicationPoint  ( 0 0 0 );\n"
        << "            table\n"
        << "            (\n"
        << "                ( 0.0 ( 0 0 0 ) )\n"
        << "                ( 1.0 ( 50 0 0 ) )\n"
        << "                ( 2.0 ( 0 0 0 ) )\n"
        << "            );\n"
        << "        }\n"
        << "        */\n"
        << "    }\n"
        << "}\n\n\n"
        << "// -----------------------------------------------------------------------------\n"
        << "// 9. Console Output & Motion Logging\n"
        << "// -----------------------------------------------------------------------------\n"
        << "writeMotionLog      on;                 // Write CSV to postProcessing/fallingMotion/motion.dat (auto-yields to fallingMotion FO)\n\n"
        << "print\n"
        << "{\n"
        << "    frameVel            on;             // Frame velocity V_frame [m/s]\n"
        << "    frameAcc            on;             // Frame acceleration a_frame [m/s^2]\n"
        << "    altitude            on;             // Integrated altitude z [m]\n"
        << "    pressureForce       off;            // Integrated surface pressure force [N]\n"
        << "    viscousForce        off;            // Integrated surface viscous shear force [N]\n"
        << "    aeroForce           on;             // Total fluid force (pressure + viscous) [N]\n"
        << "    gravityForce        on;             // Gravitational force m*g [N]\n"
        << "    netForce            on;             // Net translational force [N]\n"
        << "    externalForce       on;             // Active external force [N]\n"
        << "    meanFlow            on;             // Ambient mean flow velocity U_mean(z) [m/s]\n"
        << "    relativeVel         on;             // Freestream relative velocity U_mean - V_frame [m/s]\n"
        << "    speedOfSound        on;             // Speed of sound [m/s]\n"
        << "    machNumber          on;             // Freestream Mach number\n"
        << "    maxLocalMachNumber  on;             // Peak local cell Mach number (freeBodyRhoPimpleFoam)\n"
        << "    dynamicPressure     off;            // Dynamic pressure 0.5*rho*|U_rel|^2 [Pa]\n"
        << "}\n\n"
        << "// ************************************************************************* //\n";

    Info<< "Successfully generated " << dictPath << endl;

    return 0;
}

// ************************************************************************* //
