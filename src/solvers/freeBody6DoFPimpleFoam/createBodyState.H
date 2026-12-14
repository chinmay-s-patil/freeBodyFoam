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
\*---------------------------------------------------------------------------*/

// ============================================================
//  createBodyState.H — 6DoF Rotational State Initialization
// ============================================================

#include "uniformDimensionedFields.H"
#include "quaternion.H"
#include "mathematicalConstants.H"
#include "OFstream.H"

Info<< "Reading 6DoF body rotational configuration from fallingFrameDict\n" << endl;

const dictionary& rotorDict =
    fallingFrameDict.found("body")
  ? fallingFrameDict.subDict("body")
  : (
        fallingFrameDict.found("rotor")
      ? fallingFrameDict.subDict("rotor")
      : fallingFrameDict
    );

const point hubOrigin
(
    rotorDict.found("origin")
  ? rotorDict.get<point>("origin")
  : rotorDict.getOrDefault<point>("hubOrigin", point::zero)
);

if (!rotorDict.found("momentOfInertia") && !rotorDict.found("inertiaPrincipal"))
{
    FatalErrorInFunction
        << "Mandatory entry 'momentOfInertia' (or legacy 'inertiaPrincipal') "
        << "not found in 6DoF body rotational configuration."
        << exit(FatalError);
}

const vector Ib
(
    rotorDict.found("momentOfInertia")
  ? rotorDict.get<vector>("momentOfInertia")
  : rotorDict.get<vector>("inertiaPrincipal")
);

if (Ib.x() <= 0.0 || Ib.y() <= 0.0 || Ib.z() <= 0.0)
{
    FatalErrorInFunction
        << "Principal moments of inertia must be strictly positive: "
        << Ib << exit(FatalError);
}

// Body inertia tensor in solver/mesh frame
tensor JbCalc(Ib.x(), 0, 0,  0, Ib.y(), 0,  0, 0, Ib.z());

if (rotorDict.found("meshTiltAngleDeg"))
{
    const scalar tiltAngleDeg = rotorDict.get<scalar>("meshTiltAngleDeg");
    const vector tiltAxis = rotorDict.getOrDefault<vector>("meshTiltAxis", vector(1, 0, 0));
    const tensor R0 = quaternion(normalised(tiltAxis), tiltAngleDeg * constant::mathematical::pi / 180.0).R();
    JbCalc = R0 & JbCalc & R0.T();
    Info<< "  Mesh pre-tilt angle: " << tiltAngleDeg << " deg about axis " << tiltAxis << endl;
}
else if (rotorDict.found("meshTiltOrientation"))
{
    const tensor R0(rotorDict.get<tensor>("meshTiltOrientation"));
    JbCalc = R0 & JbCalc & R0.T();
}
else if (rotorDict.found("inertiaTensor"))
{
    JbCalc = rotorDict.get<tensor>("inertiaTensor");
}

const tensor Jb = JbCalc;
Info<< "  Body inertia tensor in solver/mesh frame: " << Jb << endl;
const tensor JbInv = inv(Jb);

const vector addedInertiaPrincipal
(
    rotorDict.found("addedMomentOfInertia")
  ? rotorDict.get<vector>("addedMomentOfInertia")
  : rotorDict.getOrDefault<vector>("addedInertiaPrincipal", vector::zero)
);

const tensor JbEffCalc
(
    Ib.x() + addedInertiaPrincipal.x(), 0, 0,
    0, Ib.y() + addedInertiaPrincipal.y(), 0,
    0, 0, Ib.z() + addedInertiaPrincipal.z()
);
const tensor JbEff = JbEffCalc;
const tensor JbEffInv = inv(JbEff);

const vector rotFreedom
(
    rotorDict.getOrDefault<vector>("rotationFreedom", vector::one)
);

const vector rotorDamping
(
    rotorDict.getOrDefault<vector>("damping", vector::zero)
);

const bool reportRotor
(
    rotorDict.getOrDefault<bool>("report", true)
);

// Initial angular velocity in body frame [rad/s]
vector omegaB
(
    rotorDict.getOrDefault<vector>("initialOmega", vector::zero)
);

// Initial attitude quaternion (body -> world)
quaternion qBody = quaternion::I;

if (rotorDict.found("initialOrientation"))
{
    tensor rotTensor(rotorDict.get<tensor>("initialOrientation"));
    qBody = quaternion(rotTensor);
    qBody.normalise();
}
else if (rotorDict.found("initialAngleDeg"))
{
    const scalar angleDeg = rotorDict.get<scalar>("initialAngleDeg");
    const vector axis = rotorDict.getOrDefault<vector>("initialAxis", vector(1, 0, 0));
    const scalar angleRad = angleDeg * constant::mathematical::pi / 180.0;
    qBody = quaternion(normalised(axis), angleRad);
    qBody.normalise();
}

// Check for restart fields in the current time directory
uniformDimensionedScalarField attitudeW
(
    IOobject
    (
        "attitudeW",
        runTime.timeName(),
        "uniform",
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    dimensionedScalar("attitudeW", dimless, qBody.w())
);

uniformDimensionedVectorField attitudeVec
(
    IOobject
    (
        "attitudeVec",
        runTime.timeName(),
        "uniform",
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    dimensionedVector("attitudeVec", dimless, qBody.v())
);

// If restart file was read, reconstruct qBody
if (attitudeW.headerOk() && attitudeVec.headerOk())
{
    qBody = quaternion(attitudeW.value(), attitudeVec.value());
    qBody.normalise();
    Info<< "  [Restart] Reconstructed attitude quaternion from time "
        << runTime.timeName() << ": w=" << qBody.w() << " v=" << qBody.v() << endl;
}

uniformDimensionedVectorField angularVelocity
(
    IOobject
    (
        "angularVelocity",
        runTime.timeName(),
        "uniform",
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    dimensionedVector("angularVelocity", inv(dimTime), omegaB)
);

if (angularVelocity.headerOk())
{
    omegaB = angularVelocity.value();
    Info<< "  [Restart] Restored angular velocity from time "
        << runTime.timeName() << ": " << omegaB << " rad/s" << endl;
}

uniformDimensionedVectorField aeroMoment
(
    IOobject
    (
        "aeroMoment",
        runTime.timeName(),
        "uniform",
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    dimensionedVector("aeroMoment", dimForce*dimLength, vector::zero)
);

uniformDimensionedVectorField eulerAngleDeg
(
    IOobject
    (
        "eulerAngleDeg",
        runTime.timeName(),
        "uniform",
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    dimensionedVector
    (
        "eulerAngleDeg",
        dimless,
        qBody.eulerAngles(quaternion::XYZ) * (180.0 / constant::mathematical::pi)
    )
);

// Predictor state holders
quaternion qBody_old = qBody;
vector omegaB_old = omegaB;

// Initialize log file for tumble tracking
autoPtr<OFstream> tumbleLogPtr;
if (Pstream::master())
{
    fileName tumbleDir = runTime.globalPath() / "postProcessing" / "6DoFMotion";
    mkDir(tumbleDir);
    fileName tumbleFile = tumbleDir / "motion.dat";

    bool exists = isFile(tumbleFile);
    tumbleLogPtr.reset(new OFstream(tumbleFile, IOstreamOption(), IOstreamOption::APPEND));

    if (!exists)
    {
        tumbleLogPtr()
            << "# Time(s)\t"
            << "Omega_x(rad/s)\tOmega_y(rad/s)\tOmega_z(rad/s)\t"
            << "RPM_x\tRPM_y\tRPM_z\t"
            << "Moment_x(N.m)\tMoment_y(N.m)\tMoment_z(N.m)\t"
            << "Angle_x(deg)\tAngle_y(deg)\tAngle_z(deg)\t"
            << "Quat_w\tQuat_x\tQuat_y\tQuat_z" << nl;
        tumbleLogPtr().flush();
    }
}
