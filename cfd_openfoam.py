#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae cfd`, by OpenFOAM: steady, incompressible flow through one part, or around an object.

A scenario with `domain: around` is a stream past an object, and is
`around_openfoam`'s. Everything below is of the other question, a flow through:
steady and laminar.

The part is read as the **fluid volume** -- the space the fluid is in, not the
wall around it: a duct is analysed by declaring its bore as a part. With `domain:
inside` the fluid is what a part or an assembly encloses, and it is PartCAD that
hands over the solid of it, closed at the ports: the same question from here on.

The boundary conditions are the `cfd:` keys, applied to the surfaces their ports
cover (PartCAD has turned each port's sketch into faces before this runs):

* `load:` names where the flow is **driven** in, as a force. A force over the
  surface it acts on is a pressure, and a pressure difference is what drives an
  incompressible flow -- so a `load:` of 5 mN on an inlet of 78.5 mm^2 holds
  that inlet at 63.7 Pa above the outlet.
* `flow:` and `speed:` name how much of it comes in at an inlet, or how fast: PartCAD hands
  over both of whichever was stated, and the pressure that takes is what is found. The
  flow comes in with the profile it would have out of a long duct of its shape.
* `outlet:` names where it **leaves**, held at the reference pressure.
* Every other surface is a **wall**: no slip, the fluid is held still against
  it. `fix:` may name walls as well; it changes nothing, since everything that
  is not an inlet or an outlet is one already.

The pipeline: gmsh meshes the part into tetrahedra with each condition's faces
named; `gmshToFoam` reads that; `polyDualMesh` turns the tetrahedra into their
dual polyhedra, because a cell-centred solver on raw tetrahedra is a poor
solver (13% low on the example's pipe, against 0.4% on the same mesh's dual);
`simpleFoam` marches to a steady state; and the result is read back from the
case's ASCII files, with no OpenFOAM library in Python at all.

What goes back is a glTF at `path`, the part's boundary coloured by pressure;
`findings`, what the analysis has to say about the part; one line of `notes`
summing the run up; and `measurements`, the numbers it arrived at, under
PartCAD's names and in SI --

    flow_rate       m^3/s  the volume leaving through the outlets each second
    peak_speed      m/s    the highest speed in any cell
    mean_speed      m/s    the flow rate over the outlets' area
    pressure_drop   Pa     static pressure, inlets minus outlets
    reynolds               at the outlets: laminar below about 2300

A part that states a `validation:` is judged by those, against limits of its
own (`flow_rate >= 1.5e-6 and peak_speed <= 0.05`), and the findings of this
package's thresholds are only reported beside it. A part that states none passes
when `findings` is empty, which is what `pc qual test`'s `cfd` check requires
of it.
"""

import math
import os
import re
import sys
import tempfile

# `runpy.run_path()` leaves the script's directory off `sys.path`, so the
# sibling module below is not importable without saying where it is.
sys.path.append(os.path.dirname(__file__))
import around_openfoam  # noqa: E402
import openfoam_common as foam  # noqa: E402
from openfoam_common import support  # noqa: E402

ERROR = "error"
WARNING = "warning"
INFO = "info"

M2_PER_MM2 = 1e-6

# Where laminar flow ends in a pipe, and the analysis with it: past this the
# answer is a laminar solution to a problem that is not laminar.
TURBULENT_REYNOLDS = 2300.0


def process(path, request):
    try:
        if request.get("stream") is not None:
            with tempfile.TemporaryDirectory() as case:
                case = foam.kept_in(case)
                return around_openfoam.analyse(
                    request, case, lambda *surface: _hand_over(path, request, *surface, location="face")
                )
        return _analyse(path, request)
    except (support.ToolMissing, support.ToolFailed) as e:
        return support.failed(e)


def _analyse(path, request):
    findings = []
    density = float(request.get("density", 1.204))
    viscosity = float(request.get("viscosity", 1.82e-5))

    inlets, inlet_records, inlet_empty = support.condition_groups(request, "load", "inlet")
    fed, fed_records, fed_empty = support.condition_groups(request, "flow", "fed")
    outlets, outlet_records, outlet_empty = support.condition_groups(request, "outlet", "outlet")
    for record in inlet_empty + fed_empty + outlet_empty:
        findings.append(_nothing_covered(record))
    if not inlet_records and not fed_records:
        raise support.ToolFailed(
            "'cfd:' drives nothing: name an inlet under 'load:', with the force behind the flow, or under 'flow:', with how "
            "much of it comes in, on a port whose sketch lies on a surface of the part"
        )
    if not outlet_records:
        raise support.ToolFailed(
            "'cfd:' names no outlet, so the flow has nowhere to go and the problem has no downstream pressure "
            "reference: name where it leaves under 'outlet:', on a port whose sketch lies on a surface of the part"
        )

    with tempfile.TemporaryDirectory() as case:
        case = foam.kept_in(case)
        msh = os.path.join(case, "part.msh")
        mesh = support.mesh(
            request,
            {**inlets, **fed, **outlets},
            size=float(request.get("mesh_size", 0.05)),
            order=1,
            rest="walls",
            files=[msh],
        )
        if mesh.unmatched:
            findings.append(
                {
                    "severity": INFO,
                    "message": "%d surface(s) of the mesh match no face of the part and are treated as walls"
                    % len(mesh.unmatched),
                }
            )

        walls = ["walls"]
        pressures = {}
        for index, record in enumerate(inlet_records):
            area = float(record["area"]) * M2_PER_MM2
            pressures["inlet%d" % index] = float(record["load"]) / area
        rates = {"fed%d" % index: float(record["flow"]) for index, record in enumerate(fed_records)}
        # The dictionaries first: every OpenFOAM application, the mesh
        # converter included, starts by reading the case's controlDict.
        _write_case(case, request, pressures, list(outlets), walls, density, viscosity, rates)
        foam.run(case, "gmshToFoam", msh)
        foam.retype_patches(case, walls)
        if request.get("poly_dual", True):
            foam.run(
                case, "polyDualMesh", "%g" % float(request.get("feature_angle", 70)), "-overwrite", "-concaveMultiCells"
            )

        if rates:
            # How the flow comes in is of the mesh's own faces, which there are only now.
            mesh = foam.read_points(case), foam.read_faces(case)
            let_in = {name: _let_in(case, name, rate, mesh) for name, rate in rates.items()}
            _write_case(case, request, pressures, list(outlets), walls, density, viscosity, let_in)

        log = foam.run(case, "simpleFoam")
        iterations = _iterations(log)
        time = foam.latest_time(case)
        cell_count = max(foam.read_owner(case)) + 1
        # The speed in every cell, at its centre: a finite-volume solver has a
        # velocity there and nowhere else, so that is what the peak is over.
        speeds = [math.sqrt(x * x + y * y + z * z) for x, y, z in foam.read_cells(case, time, "U", cell_count)]
        kinematic = foam.read_cells(case, time, "p", len(speeds))
        pressure = [value * density for value in kinematic]
        # What leaves: the solver's own volume flux through every outlet face,
        # in m^3/s. A boundary face's normal points out of the fluid, so the
        # flux is positive where the flow goes out -- and a patch with no flux
        # written is one the mesh does not have, through which nothing left.
        flow = 0.0
        for name in outlets:
            flow += sum(foam.read_patch(case, time, "phi", name) or [0.0])
        # The static pressure at each end, averaged over its faces by area.
        # Kinematic, as 'p' is in an incompressible solver -- pressure over
        # density -- until it is multiplied back by the density.
        areas = foam.patch_areas(case, [*inlets, *fed, *outlets])
        upstream = foam.patch_mean(case, time, "p", [*inlets, *fed], areas)
        downstream = foam.patch_mean(case, time, "p", outlets, areas)
        pressure_drop = None
        if upstream is not None and downstream is not None:
            pressure_drop = (upstream - downstream) * density

        vertices, triangles, values = foam.boundary_surface(case, pressure)
        _hand_over(path, request, vertices, triangles, values)

    # The outlets' area as PartCAD measured it on the part, which PartCAD's
    # other flow implementations divide by too: the mesh's patches are the same
    # faces cut into flat polygons, a fraction of a percent short on a round bore.
    outlet_area = sum(float(record["area"]) for record in outlet_records) * M2_PER_MM2
    measured = _measurements(flow, max(speeds, default=None), pressure_drop, outlet_area, density, viscosity)
    mean_speed = measured.get("mean_speed", 0.0)
    reynolds = measured.get("reynolds", 0.0)
    peak_speed = measured.get("peak_speed", 0.0)

    findings.extend(_validity(iterations, reynolds, request))
    findings.extend(_verdict(peak_speed, flow, request))

    applied = ", ".join(
        ["%.4g Pa" % value for value in pressures.values()] + ["%.4g m^3/s let in" % rate for rate in rates.values()]
    )
    return {
        "success": True,
        "findings": findings,
        # What a part's 'validation:' reads. Reported whether or not there is a
        # finding, since a validation may be what replaces the thresholds that
        # made one; a PartCAD older than the one that reads it leaves it unread.
        "measurements": measured,
        # Said of every run, found anything or not: a note, which PartCAD logs
        # as INFO, rather than a warning, since a run that went fine has given
        # the reader nothing to act on.
        "notes": [
            "Flow rate %.4g m^3/s (%.4g L/min), mean outlet speed %.4g m/s, peak speed %.4g m/s, Reynolds number "
            "%.3g, driven by %s, over %d cells%s"
            % (
                flow,
                flow * 60000.0,
                mean_speed,
                peak_speed,
                reynolds,
                applied,
                len(speeds),
                ", steady after %d iterations" % iterations if iterations is not None else "",
            )
        ],
    }


def _hand_over(path, request, points, triangles, pressure, location="point"):
    """The surface and the pressure on it: as values where PartCAD made a record, and else as a coloured model.

    Points in metres, and the pressure in Pa, of each point or of each triangle.
    """
    kept = getattr(support, "Record", lambda _request: None)(request)
    if kept:
        points = [[float(each) for each in point] for point in points]
        result = kept.result(points, [[int(k) for k in triangle] for triangle in triangles])
        values = [float(each) for each in pressure]
        result.field("pressure", values, unit="Pa", location=location, quantity="pressure")
        result.default("pressure")
        kept.write()
        return
    if location == "face":
        # A model has a colour a point: each triangle with points of its own.
        points = [points[k] for triangle in triangles for k in triangle]
        pressure = [value for value in pressure for _ in range(3)]
        triangles = [(k, k + 1, k + 2) for k in range(0, len(points), 3)]
    support.write_glb(path, points, triangles, pressure)


def _let_in(case, name, rate, mesh=None):
    """The speed at each face of an inlet that is let `rate` in, in m^3/s, as OpenFOAM writes a field on a patch."""
    speeds, areas, looks = foam.developed_profile(case, name, mesh)
    # A face of the mesh's edge looks out of the fluid, and the flow goes the other way.
    inwards = -(speeds * rate / areas.sum())[:, None] * looks
    return "nonuniform List<vector> %d ( %s )" % (
        len(inwards),
        " ".join("(%.10g %.10g %.10g)" % tuple(v) for v in inwards),
    )


def _measurements(flow, peak_speed, pressure_drop, outlet_area, density, viscosity):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    Everything in SI, which is what OpenFOAM works in and what PartCAD states a
    flow in, so nothing is converted: `flow` the volume leaving in m^3/s,
    `peak_speed` in m/s, `pressure_drop` in Pa -- already multiplied back by
    the density -- `outlet_area` in m^2, `density` in kg/m^3 and `viscosity`
    the dynamic one, in Pa*s. A name with nothing honest behind it is left
    out rather than reported as nought: no outlet area is no mean speed and no
    Reynolds number, and a pressure the solver wrote on no inlet or on no
    outlet is no pressure drop.
    """
    measured = {"flow_rate": float(flow)}
    if peak_speed is not None:
        measured["peak_speed"] = float(peak_speed)
    if outlet_area > 0:
        mean_speed = flow / outlet_area
        measured["mean_speed"] = float(mean_speed)
        measured["reynolds"] = float(_reynolds(mean_speed, outlet_area, density, viscosity))
    if pressure_drop is not None:
        measured["pressure_drop"] = float(pressure_drop)
    return measured


def _reynolds(mean_speed, outlet_area, density, viscosity):
    """The Reynolds number at the outlets, across the diameter of a circle of their area.

    The one formula every PartCAD flow implementation states it by, so that a
    validation's `reynolds` is the same number whichever of them answered: for
    a round bore that diameter is the bore's own, and for any other outlet it
    is a length of the right size.
    """
    return density * abs(mean_speed) * math.sqrt(4.0 * outlet_area / math.pi) / viscosity


def _validity(iterations, reynolds, request):
    """What says the numbers cannot be trusted, as findings.

    None of them names a `limit`, deliberately: a flow that did not settle has
    no steady-state numbers to hold a limit against, and a flow past what a
    laminar model represents has laminar numbers for a flow that is not, so a
    part's `validation:` cannot stand in for either -- PartCAD fails the
    scenario over them whatever it says.
    """
    findings = []
    if iterations is None:
        findings.append(
            {
                "severity": WARNING,
                "message": (
                    "The flow did not settle within %d iterations, so these numbers are not a steady state. "
                    "Raise 'iterations', or refine the mesh where the flow turns."
                    % int(request.get("iterations", 2000))
                ),
            }
        )
    if reynolds > TURBULENT_REYNOLDS:
        findings.append(
            {
                "severity": WARNING,
                "message": (
                    "The flow is likely turbulent (Reynolds number about %.0f, past %.0f), and this analysis is "
                    "laminar: the flow rate it reports is not what a turbulent flow would carry."
                    % (reynolds, TURBULENT_REYNOLDS)
                ),
            }
        )
    return findings


def _nothing_covered(record):
    """A condition that landed on nothing: with no `limit`, since the flow solved is not the one asked about."""
    return {
        "severity": WARNING,
        "message": (
            "The port covers no surface of the part, so the condition on it did nothing. Draw its interface "
            "with a sketch that lies on a face -- a circle of the bore's radius for a pipe's end -- or place "
            "the port on the face."
        ),
        "where": record.get("port") or record.get("interface_label") or "a port",
    }


def _verdict(peak_speed, flow, request):
    """What the numbers mean, as findings: thresholds the package configured.

    Each finding names the parameter that decided it, as `limit`: a part that
    states a `validation:` has replaced these with limits of its own, and
    PartCAD does not fail it over one of them. What says the numbers cannot be
    trusted is '_validity()', and names none.
    """
    findings = []
    limit = request.get("max_velocity")
    if limit is not None and peak_speed > float(limit):
        findings.append(
            {
                "severity": WARNING,
                "message": "The flow reaches %.3g m/s, past the %.3g m/s it is allowed." % (peak_speed, float(limit)),
                "where": "peak speed",
                "limit": "max_velocity",
            }
        )
    minimum = request.get("min_flow_rate")
    if minimum is not None and flow < float(minimum):
        findings.append(
            {
                "severity": WARNING,
                "message": "The part passes %.4g m^3/s, short of the %.4g m^3/s it has to." % (flow, float(minimum)),
                "where": "flow rate",
                "limit": "min_flow_rate",
            }
        )
    return findings


def _iterations(log):
    """How many iterations simpleFoam took to settle, or None when it ran out of them first.

    simpleFoam says so when every residual of 'residualControl' is below its
    bound, and stops there; one that reaches 'endTime' instead stops just the
    same, exit code and all, and only the absence of this line tells them apart.
    """
    match = re.search(r"SIMPLE solution converged in (\d+) iterations", log)
    return int(match.group(1)) if match else None


def _write_case(case, request, pressures, outlets, walls, density, viscosity, rates=None):
    """The dictionaries of a steady laminar incompressible case.

    Pressures are kinematic -- divided by the density -- because that is what an
    incompressible solver in OpenFOAM solves for. The inlets are held at their
    pressure and the outlets at zero, and the velocity on both is left to follow
    from that ('pressureInletOutletVelocity'), which is how a flow driven by a
    pressure difference is posed. An inlet of `rates` is let so many m^3/s in through, with the
    profile it would have out of a long duct. Walls are no-slip.
    """
    iterations = int(request.get("iterations", 2000))
    residual = float(request.get("residual", 1e-6))
    foam.write(
        case,
        "system/controlDict",
        "dictionary",
        """
application     simpleFoam;
startFrom       latestTime;
stopAt          endTime;
endTime         %d;
deltaT          1;
writeControl    timeStep;
writeInterval   %d;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
runTimeModifiable false;
""" % (iterations, iterations),
    )
    foam.write(
        case,
        "system/fvSchemes",
        "dictionary",
        """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""",
    )
    foam.write(
        case,
        "system/fvSolution",
        "dictionary",
        """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance %g; relTol 0.01; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance %g; relTol 0.01; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 2;
    consistent yes;
    residualControl { p %g; U %g; }
}
relaxationFactors { equations { U 0.9; ".*" 0.9; } fields { p 1.0; } }
""" % (residual * 1e-4, residual * 1e-4, residual, residual * 0.1),
    )
    nu = viscosity / density
    foam.write(case, "constant/transportProperties", "dictionary", "transportModel Newtonian;\nnu %.10g;\n" % nu)
    foam.write(case, "constant/turbulenceProperties", "dictionary", "simulationType laminar;\n")

    p_patches = []
    u_patches = []
    for name, value in pressures.items():
        p_patches.append("    %s { type fixedValue; value uniform %.10g; }" % (name, value / density))
        u_patches.append("    %s { type pressureInletOutletVelocity; value uniform (0 0 0); }" % name)
    for name, let_in in (rates or {}).items():
        # The gradient the flow has there, which is next to none: written with its values, unlike 'zeroGradient'.
        p_patches.append("    %s { type fixedFluxPressure; value uniform 0; }" % name)
        # A number until there is a mesh to say it face by face for.
        value = let_in if isinstance(let_in, str) else "uniform (0 0 0)"
        u_patches.append("    %s { type fixedValue; value %s; }" % (name, value))
    for name in outlets:
        p_patches.append("    %s { type fixedValue; value uniform 0; }" % name)
        u_patches.append("    %s { type pressureInletOutletVelocity; value uniform (0 0 0); }" % name)
    for name in walls:
        p_patches.append("    %s { type zeroGradient; }" % name)
        u_patches.append("    %s { type noSlip; }" % name)
    foam.write(
        case,
        "0/p",
        "volScalarField",
        "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n%s\n}\n" % "\n".join(p_patches),
    )
    foam.write(
        case,
        "0/U",
        "volVectorField",
        "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n%s\n}\n"
        % "\n".join(u_patches),
    )


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
