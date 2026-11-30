#!/usr/bin/env python3
"""
Writes case_design/ and case_shock/ (blueCFD-Core 2024 / OpenFOAM-12, shockFluid).

    python3 tools/gen_cases.py .

Only needed if you change the geometry (tools/nozzle_geometry.py), the mesh size or
the back pressures below. The two cases are already in the repository.
"""
import os, shutil, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nozzle_geometry as geo
OUT = sys.argv[1] if len(sys.argv) > 1 else "."
P0, T0 = 1.0e5, 300.0
RUNS = {"case_design": (0.09393, "design back pressure: shock-free, perfectly expanded, M_exit = 2.197"),
        "case_shock":  (0.75,    "pb/p0 = 0.75: normal shock in the diverging part at x = 0.418 m")}
DZ, NXC, NXD, NY, GC, NPOLY = 0.01, 120, 300, 50, 0.5, 60

xs = [0.0, geo.XT, geo.L]; V = []; I = {}
for z, t in ((-DZ/2, "b"), (DZ/2, "f")):
    for k, x in enumerate(xs):
        I[f"s{t}{k}"] = len(V); V.append((x, 0.0, z))
        I[f"w{t}{k}"] = len(V); V.append((x, float(geo.height(x)), z))
blocks, edges = [], []
P = {"inlet": [], "outlet": [], "wall": [], "symmetry": [], "frontAndBack": []}
for k, (nx, gx) in enumerate(((NXC, GC), (NXD, 1))):
    a, b = k, k+1
    q = lambda t: [I[f"s{t}{a}"], I[f"s{t}{b}"], I[f"w{t}{b}"], I[f"w{t}{a}"]]
    h = q("b") + q("f")
    blocks.append(f"    hex ({' '.join(map(str, h))}) ({nx} {NY} 1) simpleGrading ({gx} 1 1)")
    if k == 0: P["inlet"].append((h[0], h[4], h[7], h[3]))
    if k == 1: P["outlet"].append((h[1], h[2], h[6], h[5]))
    P["wall"].append((h[3], h[7], h[6], h[2])); P["symmetry"].append((h[0], h[1], h[5], h[4]))
    P["frontAndBack"] += [(h[0], h[3], h[2], h[1]), (h[4], h[5], h[6], h[7])]
    xe = np.linspace(xs[a], xs[b], NPOLY+2)[1:-1]; he = geo.height(xe)
    for t, z in (("b", -DZ/2), ("f", DZ/2)):
        pts = "\n".join(f"            ({x:.9g} {y:.9g} {z:.9g})" for x, y in zip(xe, he))
        edges.append(f"    spline {I[f'w{t}{a}']} {I[f'w{t}{b}']}\n        (\n{pts}\n        )")
TYPES = dict(wall="wall", symmetry="symmetryPlane", frontAndBack="empty")

def hdr(cls, loc, obj):
    return f"""/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  12
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""
END = "\n// ************************************************************************* //\n"

for case, (pr, desc) in RUNS.items():
    O = f"{OUT}/{case}"; PB = pr * P0
    shutil.rmtree(O, ignore_errors=True)
    for d in ("0", "constant", "system"): os.makedirs(f"{O}/{d}")
    def w(path, body, cls="dictionary"):
        with open(f"{O}/{path}", "w", newline="\n") as f:
            f.write(hdr(cls, os.path.dirname(path), os.path.basename(path)) + body.strip("\n") + "\n" + END)

    w("system/blockMeshDict", f"""
// Planar 2D converging-diverging (de Laval) nozzle, upper half (symmetry plane y = 0)
// throat half-height {geo.HT} m at x = {geo.XT} m, A_in/A* = A_exit/A* = 2, length {geo.L} m
// {(NXC+NXD)*NY} cells, one cell deep ({DZ} m)

convertToMeters 1;

vertices
(
""" + "\n".join(f"    ({x:.9g} {y:.9g} {z:.9g})" for x, y, z in V) + """
);

blocks
(
""" + "\n".join(blocks) + """
);

edges
(
""" + "\n".join(edges) + """
);

boundary
(
""" + "\n".join(f"""    {p}
    {{
        type {TYPES.get(p, 'patch')};
        faces
        (
""" + "\n".join(f"            ({' '.join(map(str, fc))})" for fc in fl) + """
        );
    }""" for p, fl in P.items()) + """
);
""")

    w("0/p", f"""
// inlet:  stagnation pressure p0 = {P0:g} Pa (isentropic total pressure, so the inlet
//         Mach number is set by the nozzle, not imposed)
// outlet: non-reflecting (waveTransmissive), relaxes to the back pressure pb = {PB:g} Pa.
//         Waves leave through it instead of bouncing back into the nozzle.
dimensions      [1 -1 -2 0 0 0 0];

internalField   uniform {P0:g};     // setFields lowers x > {geo.XT} m to pb (see setFieldsDict)

boundaryField
{{
    inlet
    {{
        type            totalPressure;
        rho             none;
        psi             psi;
        gamma           1.4;
        p0              uniform {P0:g};
        value           uniform {P0:g};
    }}
    outlet
    {{
        type            waveTransmissive;
        field           p;
        psi             psi;
        gamma           1.4;
        fieldInf        {PB:g};
        lInf            0.5;
        value           uniform {PB:g};
    }}
    wall
    {{
        type            zeroGradient;
    }}
    symmetry
    {{
        type            symmetryPlane;
    }}
    frontAndBack
    {{
        type            empty;
    }}
}}""", "volScalarField")

    w("0/T", f"""
dimensions      [0 0 0 1 0 0 0];

internalField   uniform {T0:g};

boundaryField
{{
    inlet
    {{
        type            totalTemperature;
        gamma           1.4;
        T0              uniform {T0:g};
        value           uniform {T0:g};
    }}
    outlet
    {{
        type            inletOutlet;
        inletValue      uniform {T0:g};
        value           uniform {T0:g};
    }}
    wall
    {{
        type            zeroGradient;
    }}
    symmetry
    {{
        type            symmetryPlane;
    }}
    frontAndBack
    {{
        type            empty;
    }}
}}""", "volScalarField")

    w("0/U", """
dimensions      [0 1 -1 0 0 0 0];

internalField   uniform (0 0 0);

boundaryField
{
    inlet
    {
        type            pressureInletOutletVelocity;
        value           uniform (0 0 0);
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform (0 0 0);
        value           uniform (0 0 0);
    }
    wall
    {
        type            slip;
    }
    symmetry
    {
        type            symmetryPlane;
    }
    frontAndBack
    {
        type            empty;
    }
}""", "volVectorField")

    w("constant/physicalProperties", """
// air as a calorically perfect, inviscid gas: gamma = 1.4, R = 287 J/kg K
thermoType
{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}

mixture
{
    specie
    {
        molWeight       28.9644;
    }
    thermodynamics
    {
        Cp              1004.5;
        hf              0;
    }
    transport
    {
        mu              0;
        Pr              1;
    }
}""")

    w("constant/momentumTransport", """
simulationType  laminar;      // mu = 0 in physicalProperties, so the flow is inviscid (Euler)""")

    w("system/setFieldsDict", f"""
// start like a shock tube: reservoir gas (p0, T0) up to the throat, gas at the
// back pressure downstream of it. Removing this "diaphragm" at t = 0 starts the
// nozzle; the starting shock runs out through the exit.
defaultFieldValues
(
    volVectorFieldValue U (0 0 0)
    volScalarFieldValue T {T0:g}
    volScalarFieldValue p {P0:g}
);

regions
(
    boxToCell
    {{
        box ({geo.XT} -1 -1) (10 1 1);
        fieldValues
        (
            volScalarFieldValue p {PB:g}
        );
    }}
);""")

    w("system/controlDict", f"""
// {desc}
application     foamRun;
solver          shockFluid;

startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         0.02;           // about 10 flow-through times

deltaT          1e-8;
adjustTimeStep  yes;
maxCo           0.2;            // 0.5 was unstable on this mesh, 0.2 is safe
maxDeltaT       1;

writeControl    adjustableRunTime;
writeInterval   0.002;
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;

functions
{{
    #includeFunc MachNo
    #includeFunc patchFlowRate(funcName=massFlowInlet, patch=inlet)
    #includeFunc patchFlowRate(funcName=massFlowOutlet, patch=outlet)
    // centreline profile, compared with quasi-1D theory afterwards
    #includeFunc graphUniform(funcName=axis, start=(0 1e-5 0), end=({geo.L - 1e-6} 1e-5 0), nPoints=500, axis=x, fields=(p T U rho))
}}""")

    w("system/fvSchemes", """
fluxScheme      Kurganov;

ddtSchemes
{
    default         Euler;
}

gradSchemes
{
    default         Gauss linear;
}

divSchemes
{
    default         none;
}

laplacianSchemes
{
    default         Gauss linear corrected;
}

interpolationSchemes
{
    default         linear;
    reconstruct(rho) vanLeer;
    reconstruct(U)  vanLeerV;
    reconstruct(T)  vanLeer;
}

snGradSchemes
{
    default         corrected;
}""")

    w("system/fvSolution", """
solvers
{
    "(rho|rhoU|rhoE).*"
    {
        solver          diagonal;
    }

    "U.*"
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        nSweeps         2;
        tolerance       1e-09;
        relTol          0.01;
    }

    "e.*"
    {
        $U;
        tolerance       1e-10;
        relTol          0;
    }
}

PIMPLE
{
}""")

    w("system/decomposeParDict", """
numberOfSubdomains 4;

method          simple;

simpleCoeffs
{
    n               (4 1 1);
}""")

    with open(f"{O}/Allrun", "w", newline="\n") as f:
        f.write(f"""#!/bin/sh
# Planar de Laval nozzle, {desc}
# blueCFD-Core 2024 (OpenFOAM-12), foamRun -solver shockFluid, 4 cores
cd "${{0%/*}}" || exit 1
. $WM_PROJECT_DIR/bin/tools/RunFunctions

runApplication blockMesh
runApplication checkMesh
runApplication setFields
runApplication decomposePar
runParallel foamRun
runApplication reconstructPar
touch case.foam
""")
    with open(f"{O}/Allclean", "w", newline="\n") as f:
        f.write("""#!/bin/sh
cd "${0%/*}" || exit 1
. $WM_PROJECT_DIR/bin/tools/CleanFunctions
cleanCase
rm -f case.foam
""")
    os.chmod(f"{O}/Allrun", 0o755); os.chmod(f"{O}/Allclean", 0o755)
print("wrote", ", ".join(RUNS))
