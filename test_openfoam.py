#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""What can be checked about this package, with and without OpenFOAM in the room.

Most of it can be checked without: the readers are ASCII parsing of a format
with two spellings of the same list, which is the part most likely to be quietly
wrong; the case writer is text; the result a run hands PartCAD is built from a
canned case and read back with PartCAD's own reader; and a machine with no
OpenFOAM, or the other lineage of it, has to be told what to do rather than
shown a traceback.

The last two tests are the analysis itself, on the example's pipe: its
measurements against Hagen-Poiseuille and the record it leaves, and a solve
given too few iterations to settle. They run where OpenFOAM, gmsh and build123d
all are -- in this package's image, on a workstation that has them, and in CI
(`.github/workflows/test.yml`) -- and are skipped elsewhere.

Run with `pytest` from this directory, beside an installed `partcad` or with
`PARTCAD_WRAPPERS` naming a checkout's `src/partcad/wrappers` (for the sandbox
helpers the script imports; see `conftest.py`).
"""

import json
import math
import os
import re

import pytest

from conftest import NO_RECORD, import_needed, needs  # noqa: E402

# The script imports PartCAD's half of a run as it loads: without one it cannot
# be, and every test here is skipped, with the reason the ones that need the
# record skip with ('conftest.py').
support = pytest.importorskip("cae_support", reason=NO_RECORD)

import cfd_openfoam  # noqa: E402
import openfoam_common as foam  # noqa: E402

try:
    # PartCAD's reader of a result. The tests that read one are marked
    # 'record', and skip without it.
    import cae_result
except ImportError:
    cae_result = None

HEADER = "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n"
BANNER = (
    "/*--------------------------------*- C++ -*----------------------------------*\\\n"
    + "| banner |\n" * 8
    + "\\*---------------------------------------------------------------------------*/\n"
)


def _file(case, relative, cls, body):
    path = os.path.join(case, relative)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(BANNER + HEADER % (cls, os.path.basename(relative)) + body)


@pytest.fixture
def case(tmp_path):
    """Two cells sharing one face, every boundary face in one of two patches.

    In a directory of its own, as a run's case is: a record kept beside it, in
    'tmp_path', is not inside what it keeps.
    """
    root = str(tmp_path / "case")
    _file(root, "constant/polyMesh/points", "vectorField", "4\n(\n(0 0 0)\n(1 0 0)\n(0 1 0)\n(0 0 1)\n)\n")
    # The first face on one line, the second written long, the way OpenFOAM
    # writes a face of more than ten points.
    _file(
        root,
        "constant/polyMesh/faces",
        "faceList",
        "3\n(\n3(0 1 2)\n4\n(\n0\n1\n3\n2\n)\n3(1 2 3)\n)\n",
    )
    _file(root, "constant/polyMesh/owner", "labelList", "3\n(\n0\n0\n1\n)\n")
    # The one internal face, face 0, between cell 0 and cell 1.
    _file(root, "constant/polyMesh/neighbour", "labelList", "1\n(\n1\n)\n")
    _file(
        root,
        "constant/polyMesh/boundary",
        "polyBoundaryMesh",
        "2\n(\n    walls\n    {\n        type patch;\n        nFaces 2;\n        startFace 1;\n    }\n"
        "    outlet0\n    {\n        type patch;\n        nFaces 0;\n        startFace 3;\n    }\n)\n",
    )
    _file(
        root,
        "7/U",
        "volVectorField",
        "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> 2((1 0 0) (0 2 0));\n"
        "boundaryField\n{\n    walls { type noSlip; }\n}\n",
    )
    _file(
        root,
        "7/phi",
        "surfaceScalarField",
        "dimensions [0 3 -1 0 0 0 0];\ninternalField nonuniform List<scalar> 1(0.5);\nboundaryField\n{\n"
        "    walls { type calculated; value uniform 0; }\n"
        "    outlet0 { type calculated; value nonuniform List<scalar> 3(1e-3 2e-3 -5e-4); }\n}\n",
    )
    _file(
        root, "7/p", "volScalarField", "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 4;\nboundaryField\n{\n}\n"
    )
    os.makedirs(os.path.join(root, "0"), exist_ok=True)
    os.makedirs(os.path.join(root, "3"), exist_ok=True)
    return root


def test_faces_are_read_whichever_way_each_was_written(case):
    assert foam.read_faces(case) == [[0, 1, 2], [0, 1, 3, 2], [1, 2, 3]]


def test_a_compact_face_list_is_read_too(tmp_path):
    root = str(tmp_path)
    _file(root, "constant/polyMesh/faces", "faceCompactList", "3\n(\n0\n3\n7\n)\n7\n(\n0 1 2 0 1 3 2\n)\n")
    assert foam.read_faces(root) == [[0, 1, 2], [0, 1, 3, 2]]


def test_points_owner_and_boundary(case):
    assert foam.read_points(case)[3] == (0.0, 0.0, 1.0)
    assert foam.read_owner(case) == [0, 0, 1]
    assert foam.read_boundary(case) == {"walls": ("patch", 1, 2), "outlet0": ("patch", 3, 0)}


def test_fields_uniform_and_not(case):
    assert foam.latest_time(case) == "7"
    assert foam.read_cells(case, "7", "U", 2) == [(1.0, 0.0, 0.0), (0.0, 2.0, 0.0)]
    assert foam.read_cells(case, "7", "p", 2) == [4.0, 4.0]


def test_patch_values_and_what_has_none(case):
    assert foam.read_patch(case, "7", "phi", "outlet0") == pytest.approx([1e-3, 2e-3, -5e-4])
    assert foam.read_patch(case, "7", "phi", "walls") == [0.0]
    assert foam.read_patch(case, "7", "U", "walls") is None
    assert foam.read_patch(case, "7", "phi", "nowhere") is None


def test_boundary_surface_names_the_cell_behind_each_triangle(case):
    points, triangles, cells = foam.boundary_surface(case)
    # Face 1 (a quad, cell 0) is two triangles fanned about its first point,
    # face 2 (cell 1) one; each point of the mesh the boundary uses is there
    # once, where the faces share it, rather than once per face.
    assert cells == [0, 0, 1]
    assert points == [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0)]
    assert triangles == [(0, 1, 2), (0, 2, 3), (1, 3, 2)]
    # Face 2's own corners, points 1, 2 and 3 of the mesh, in its order: the winding is kept.
    assert [points[k] for k in triangles[2]] == [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def test_a_value_that_is_not_a_number_keeps_its_place(case):
    """C++ writes a diverged value as 'nan': read as one, so every value after it stays on its own cell."""
    _file(
        case,
        "7/U",
        "volVectorField",
        "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> 3((nan 0 0) (0 -inf 0) (0 0 3));\n"
        "boundaryField\n{\n}\n",
    )
    _file(case, "7/p", "volScalarField", "internalField nonuniform List<scalar> 3(1 -nan 2e-1);\nboundaryField\n{\n}\n")
    velocities = foam.read_cells(case, "7", "U", 3)
    assert math.isnan(velocities[0][0]) and velocities[1][1] == -math.inf and velocities[2] == (0.0, 0.0, 3.0)
    p = foam.read_cells(case, "7", "p", 3)
    assert p[0] == 1.0 and math.isnan(p[1]) and p[2] == pytest.approx(0.2)


def test_where_a_cell_is_is_the_mean_of_its_faces_centres(case):
    # Cell 1 owns face 2, (1/3, 1/3, 1/3) at its centre, and is the neighbour
    # across face 0, (1/3, 1/3, 0).
    assert foam.cell_centre(case, 1) == pytest.approx([1 / 3, 1 / 3, 1 / 6])
    assert foam.read_neighbour(case) == [1]
    assert foam.cell_centre(case, 7) is None


def test_walls_are_retyped_and_nothing_else(case):
    foam.retype_patches(case, ["walls"])
    assert foam.read_boundary(case)["walls"][0] == "wall"
    assert foam.read_boundary(case)["outlet0"][0] == "patch"


def test_a_machine_with_no_openfoam_is_told_what_to_install(monkeypatch):
    monkeypatch.delenv(foam.BASHRC_ENV, raising=False)
    monkeypatch.delenv("WM_PROJECT_DIR", raising=False)
    monkeypatch.setattr(foam, "BASHRC_CANDIDATES", ())
    monkeypatch.setattr(foam, "_conda_bashrc", lambda: None)
    with pytest.raises(support.ToolMissing) as raised:
        foam.find_bashrc()
    message = str(raised.value)
    # Both ways to have it, because a reader with a container runtime and one
    # without need different answers and the message cannot tell which it is
    # talking to.
    assert "dockerImage:" in message
    assert "apt install openfoam" in message
    assert foam.BASHRC_ENV in message


def test_a_bashrc_that_is_not_there_is_named(monkeypatch, tmp_path):
    monkeypatch.setenv(foam.BASHRC_ENV, str(tmp_path / "nowhere"))
    with pytest.raises(support.ToolMissing, match="nowhere"):
        foam.find_bashrc()


def test_the_case_holds_the_inlets_at_their_pressure(tmp_path):
    case = str(tmp_path)
    cfd_openfoam._write_case(case, {"iterations": 10}, {"inlet0": 63.66}, ["outlet0"], ["walls"], 900.0, 0.1)
    p = open(os.path.join(case, "0", "p")).read()
    # Kinematic: 63.66 Pa over 900 kg/m^3.
    assert "inlet0 { type fixedValue; value uniform 0.07073333333;" in p
    assert "outlet0 { type fixedValue; value uniform 0;" in p
    assert "walls { type zeroGradient; }" in p
    assert "walls { type noSlip; }" in open(os.path.join(case, "0", "U")).read()
    assert "nu 0.0001111111111;" in open(os.path.join(case, "constant", "transportProperties")).read()


def _duct(case, cells):
    """An inlet of `cells` by `cells` squares that is a metre a side, and the case it is of."""
    foam.write(
        case,
        "constant/polyMesh/points",
        "vectorField",
        "%d\n(\n%s\n)\n"
        % (
            (cells + 1) ** 2,
            "\n".join("(%.9g %.9g 0)" % (i / cells, j / cells) for j in range(cells + 1) for i in range(cells + 1)),
        ),
    )
    corner = lambda i, j: j * (cells + 1) + i  # noqa: E731
    faces = [
        "4(%d %d %d %d)" % (corner(i, j), corner(i, j + 1), corner(i + 1, j + 1), corner(i + 1, j))
        for j in range(cells)
        for i in range(cells)
    ]
    foam.write(case, "constant/polyMesh/faces", "faceList", "%d\n(\n%s\n)\n" % (len(faces), "\n".join(faces)))
    foam.write(
        case,
        "constant/polyMesh/boundary",
        "polyBoundaryMesh",
        "1\n(\n    fed0 { type patch; nFaces %d; startFace 0; }\n)\n" % len(faces),
    )
    return case


def test_what_comes_in_has_the_profile_of_a_long_duct(tmp_path):
    """A square one, whose fastest is 2.0963 times its mean, by the Fourier series that solves it."""
    np = pytest.importorskip("numpy")
    speeds, areas, looks = foam.developed_profile(_duct(str(tmp_path), 41), "fed0")
    assert (speeds * areas).sum() == pytest.approx(1.0) and areas.sum() == pytest.approx(1.0)
    assert speeds.max() == speeds[len(speeds) // 2] == pytest.approx(2.0963, rel=0.005)
    # Slowest in the corners, and the same from every side.
    square = speeds.reshape(41, 41)
    assert square[0, 0] == speeds.min() > 0
    assert np.allclose(square, square.T, rtol=1e-6) and np.allclose(square, square[::-1], rtol=1e-6)
    assert np.allclose(looks, [[0.0, 0.0, -1.0]] * len(speeds))


def test_an_inlet_that_is_fed_lets_so_much_in(tmp_path):
    case = _duct(str(tmp_path), 3)
    let_in = cfd_openfoam._let_in(case, "fed0", 1.5e-6)
    cfd_openfoam._write_case(case, {}, {}, ["outlet0"], ["walls"], 900.0, 0.1, {"fed0": let_in})
    assert "fed0 { type fixedFluxPressure;" in open(os.path.join(case, "0", "p")).read()
    velocity = open(os.path.join(case, "0", "U")).read()
    assert "fed0 { type fixedValue; value nonuniform List<vector> 9 ( (" in velocity
    # Into the fluid, which is where a face of the mesh's edge does not look, and all of the rate.
    each = [tuple(map(float, one)) for one in re.findall(r"\((\S+) (\S+) (\S+)\)", let_in)]
    assert sum(z / 9 for _x, _y, z in each) == pytest.approx(1.5e-6, rel=1e-6)
    assert all(z > 0 for _x, _y, z in each)


@pytest.mark.record
def test_an_analysis_with_no_outlet_says_what_is_missing():
    request = {"boundary": [{"load": 1.0, "faces": [{"index": 0}], "area": 1.0}]}
    result = cfd_openfoam.process("/nonexistent.glb", request)
    assert result["success"] is False
    assert "outlet" in result["exception"]


def test_a_face_measures_what_openfoam_makes_of_it(case):
    """Half the summed cross products: exact for a flat face, and OpenFOAM's own area for one that is not."""
    points = foam.read_points(case)
    faces = foam.read_faces(case)
    assert foam.face_area(points, faces[0]) == pytest.approx(0.5)
    # A quad folded along its diagonal, which a sum of two triangles' areas
    # would make 1.0: OpenFOAM's face area vector is the sum of the triangles'
    # area *vectors*, and its magnitude is the face's area to the solver.
    assert foam.face_area(points, faces[1]) == pytest.approx(math.sqrt(2) / 2)
    assert foam.face_area(points, faces[2]) == pytest.approx(math.sqrt(3) / 2)
    # A square a tenth of a millimetre across, over a kilometre from the
    # origin: measured from its own corner, not as a difference of millions.
    far = [(1e3, 1e3, 0.0), (1e3 + 1e-4, 1e3, 0.0), (1e3 + 1e-4, 1e3 + 1e-4, 0.0), (1e3, 1e3 + 1e-4, 0.0)]
    assert foam.face_area(far, [0, 1, 2, 3]) == pytest.approx(1e-8, rel=1e-6)


def test_a_patch_mean_weighs_each_face_by_its_area(case):
    _file(
        case,
        "constant/polyMesh/boundary",
        "polyBoundaryMesh",
        "2\n(\n    inlet0 { type patch; nFaces 2; startFace 1; }\n"
        "    outlet0 { type patch; nFaces 0; startFace 3; }\n)\n",
    )
    _file(
        case,
        "7/p",
        "volScalarField",
        "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 4;\nboundaryField\n{\n"
        "    inlet0 { type calculated; value nonuniform List<scalar> 2(1 2); }\n"
        "    outlet0 { type fixedValue; value uniform 0; }\n}\n",
    )
    _file(
        case,
        "8/p",
        "volScalarField",
        "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 4;\nboundaryField\n{\n"
        "    inlet0 { type fixedValue; value uniform 3; }\n}\n",
    )
    _file(
        case,
        "9/p",
        "volScalarField",
        "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 4;\nboundaryField\n{\n"
        "    inlet0 { type zeroGradient; }\n}\n",
    )
    areas = foam.patch_areas(case, ["inlet0", "outlet0", "nowhere"])
    assert areas["inlet0"] == pytest.approx([math.sqrt(2) / 2, math.sqrt(3) / 2])
    assert areas["outlet0"] == [] and areas["nowhere"] == []
    weighted = (math.sqrt(2) / 2 * 1 + math.sqrt(3) / 2 * 2) / (math.sqrt(2) / 2 + math.sqrt(3) / 2)
    assert foam.patch_mean(case, "7", "p", ["inlet0"], areas) == pytest.approx(weighted)
    # A patch the mesh does not have adds nothing, and all of them that is nothing at all.
    assert foam.patch_mean(case, "7", "p", ["inlet0", "outlet0", "nowhere"], areas) == pytest.approx(weighted)
    assert foam.patch_mean(case, "7", "p", ["outlet0"], areas) is None
    # One uniform value holds on every face.
    assert foam.patch_mean(case, "8", "p", ["inlet0"], areas) == pytest.approx(3.0)
    # A patch with faces and no value written makes the mean unknown.
    assert foam.patch_mean(case, "9", "p", ["inlet0"], areas) is None


def test_the_measurements_are_partcads_names_in_si():
    """Nothing converted, since OpenFOAM works in SI too -- but plain floats, whatever they were computed as."""
    numpy = pytest.importorskip("numpy")
    area = math.pi * 0.005**2
    measured = cfd_openfoam._measurements(
        numpy.float64(1.5e-6), numpy.float64(0.04), numpy.float64(63.66), area, 900.0, 0.1
    )
    assert measured == {
        "flow_rate": pytest.approx(1.5e-6),
        "peak_speed": pytest.approx(0.04),
        "mean_speed": pytest.approx(1.5e-6 / area),
        "pressure_drop": pytest.approx(63.66),
        # Across the bore's own diameter, 10 mm.
        "reynolds": pytest.approx(900.0 * (1.5e-6 / area) * 0.01 / 0.1),
    }
    assert all(type(value) is float for value in measured.values())


def test_a_measurement_with_nothing_honest_to_say_is_left_out():
    """Left out rather than reported as nought, which a validation would read as a flow that stood still."""
    measured = cfd_openfoam._measurements(1.5e-6, None, None, 0.0, 900.0, 0.1)
    assert measured == {"flow_rate": 1.5e-6}


def test_the_reynolds_number_is_the_one_every_flow_implementation_states():
    """density * |mean speed| * sqrt(4 * outlet area / pi) / viscosity: a flow backwards is as fast."""
    area = math.pi * 0.005**2
    assert cfd_openfoam._reynolds(0.02, area, 900.0, 0.1) == pytest.approx(1.8)
    assert cfd_openfoam._reynolds(-0.02, area, 900.0, 0.1) == pytest.approx(1.8)


@pytest.mark.parametrize(
    "request_, peak_speed, flow, limit",
    [
        ({"max_velocity": 50}, 80.0, 1e-3, "max_velocity"),
        ({"max_velocity": 50, "min_flow_rate": 1e-6}, 0.04, 1e-7, "min_flow_rate"),
    ],
)
@pytest.mark.record
def test_every_finding_of_a_threshold_names_it(request_, peak_speed, flow, limit):
    """What lets a part's own 'validation:' replace it: PartCAD does not fail a validated part over a 'limit'."""
    findings = cfd_openfoam._verdict(peak_speed, flow, request_)
    assert [finding["limit"] for finding in findings] == [limit]


@pytest.mark.record
def test_a_finding_that_says_the_numbers_cannot_be_trusted_names_no_limit():
    """Not settling, a flow past laminar, a port on nothing: each fails a part whatever its validation says."""
    findings = cfd_openfoam._validity(None, 5000.0, {"iterations": 10})
    assert len(findings) == 2
    assert "did not settle within 10 iterations" in findings[0]["message"]
    assert "turbulent" in findings[1]["message"]
    findings.append(cfd_openfoam._nothing_covered({"port": "inlet"}))
    assert not any("limit" in finding for finding in findings)
    assert cfd_openfoam._validity(139, 1.78, {}) == []
    # A Reynolds number nobody could work out - no outlet area - is no finding.
    assert cfd_openfoam._validity(139, None, {}) == []


# What this package said before its findings were PartCAD's shared verdicts
# ('cae_support'), word for word: moving onto them changed no message, only
# added the numbers that decided each.
SAID_BEFORE = {
    "velocity": "The flow reaches 80 m/s, past the 50 m/s it is allowed.",
    "flow_rate": "The part passes 1e-07 m^3/s, short of the 1e-06 m^3/s it has to.",
    "not_settled": (
        "The flow did not settle within 10 iterations, so these numbers are not a steady state. "
        "Raise 'iterations', or refine the mesh where the flow turns."
    ),
    "turbulent": (
        "The flow is likely turbulent (Reynolds number about 5000, past 2300), and this analysis is "
        "laminar: the flow rate it reports is not what a turbulent flow would carry."
    ),
    "nothing_covered": (
        "The port covers no surface of the part, so the condition on it did nothing. Draw its interface "
        "with a sketch that lies on a face -- a circle of the bore's radius for a pipe's end -- or place "
        "the port on the face."
    ),
    "unmatched": "2 surface(s) of the mesh match no face of the part and are treated as walls",
}


@pytest.mark.record
def test_the_shared_verdicts_say_what_this_package_always_said():
    speed, flow = cfd_openfoam._verdict(80.0, 1e-7, {"max_velocity": 50, "min_flow_rate": 1e-6}, at=[0, 0, 1.5])
    assert (speed["severity"], speed["message"], speed["where"], speed["limit"]) == (
        "warning",
        SAID_BEFORE["velocity"],
        "peak speed",
        "max_velocity",
    )
    # With the numbers that decided it, and where the peak is.
    assert (speed["peak"], speed["threshold"], speed["unit"], speed["at"]) == (80.0, 50.0, "m/s", [0.0, 0.0, 1.5])
    assert (flow["severity"], flow["message"], flow["where"], flow["limit"]) == (
        "warning",
        SAID_BEFORE["flow_rate"],
        "flow rate",
        "min_flow_rate",
    )
    settled, turbulent = cfd_openfoam._validity(None, 5000.0, {"iterations": 10})
    assert (settled["severity"], settled["message"]) == ("warning", SAID_BEFORE["not_settled"])
    assert (turbulent["severity"], turbulent["message"]) == ("warning", SAID_BEFORE["turbulent"])
    covered = cfd_openfoam._nothing_covered({"interface_label": "pipe-inlet"})
    assert (covered["severity"], covered["message"], covered["where"]) == (
        "warning",
        SAID_BEFORE["nothing_covered"],
        "pipe-inlet",
    )
    unmatched = support.unmatched_surfaces(2)
    assert (unmatched["severity"], unmatched["message"]) == ("info", SAID_BEFORE["unmatched"])
    assert support.unmatched_surfaces(0) is None


@pytest.mark.record
def test_a_peak_speed_that_is_not_a_number_cannot_be_judged():
    """Where a NaN used to pass every limit, it is an error of its own - a deliberate change of verdict."""
    (finding,) = cfd_openfoam._verdict(float("nan"), 1e-6, {"max_velocity": 50})
    assert finding["severity"] == "error"
    assert "cannot be judged" in finding["message"] and "limit" not in finding
    # A run with no cells has no peak at all, and nothing to say of one.
    assert cfd_openfoam._verdict(None, 1e-6, {"max_velocity": 50}) == []


def test_the_peak_is_the_fastest_cell_and_a_speed_that_is_not_a_number_makes_it_none():
    assert cfd_openfoam._peak([0.5, 2.0, 1.0]) == (2.0, 1)
    peak, cell = cfd_openfoam._peak([0.5, float("nan"), 1.0])
    assert math.isnan(peak) and cell is None
    assert cfd_openfoam._peak([]) == (None, None)


def test_a_run_that_ran_out_of_iterations_is_told_from_one_that_settled():
    """Both end the same way, exit code and all; only the line saying it settled tells them apart."""
    settled = "Time = 139\n...\n\nSIMPLE solution converged in 139 iterations\n\nEnd\n"
    assert cfd_openfoam._iterations(settled) == 139
    assert cfd_openfoam._iterations("Time = 3\n...\nExecutionTime = 0.2 s\n\nEnd\n") is None


# --------------------------------------------------------------------------- #
# What a run leaves: the case and the mesh, and the result as values          #
# --------------------------------------------------------------------------- #


def _solved(case, velocity="(1 0 0) (0 2 0)", pressure="0.1 0.2"):
    """The canned case as simpleFoam leaves it at time 7, read back as 'cfd_openfoam' reads it, with its mesh file.

    Kinematic pressure, as simpleFoam writes it: 0.1 and 0.2 m^2/s^2 in the two
    cells, which a fluid of 900 kg/m^3 makes 90 and 180 Pa.
    """
    _file(
        case,
        "7/U",
        "volVectorField",
        "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> 2(%s);\nboundaryField\n{\n}\n" % velocity,
    )
    _file(
        case,
        "7/p",
        "volScalarField",
        "dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<scalar> 2(%s);\nboundaryField\n{\n}\n" % pressure,
    )
    with open(os.path.join(case, "part.msh"), "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
    velocities = foam.read_cells(case, "7", "U", 2)
    pressures = [value * 900.0 for value in foam.read_cells(case, "7", "p", 2)]
    peak, cell = cfd_openfoam._peak([math.sqrt(sum(c * c for c in v)) for v in velocities])
    at = [c * 1000.0 for c in foam.cell_centre(case, cell)] if cell is not None else None
    return velocities, pressures, peak, at


def _written(case, record, request, notes, **solved):
    """What a run of the canned case keeps and hands over, read back as PartCAD reads it: '(manifest, loaded)'."""
    velocities, pressures, peak, at = _solved(case, **solved)
    kept = foam.keep(
        {"record": str(record)},
        case,
        os.path.join(case, "part.msh"),
        result=lambda kept: cfd_openfoam._result(kept, case, velocities, pressures, peak, at, request, notes),
    )
    manifest = json.loads((record / "record.json").read_text())
    assert sorted(manifest["kept"]) == kept
    assert manifest["result"] == "result.glb"
    return manifest, cae_result.load((record / "result.glb").read_bytes())


def _cell_data(loaded, name):
    """A field's numbers as PartCAD's 'vtu' export writes them, in the part's frame: per triangle, in its order."""
    vtu = cae_result.vtu_bytes(loaded).decode()
    data = vtu[vtu.index("<CellData>") :]
    data = data[data.index('Name="%s"' % name) :]
    return [float(v) for v in data[data.index(">") + 1 : data.index("</DataArray>")].split()]


@pytest.mark.record
def test_a_run_keeps_its_case_whole_and_its_mesh(case, tmp_path):
    record = tmp_path / "record"
    manifest, _loaded = _written(case, record, {}, [])
    # The mesh file is in the case, where gmshToFoam read it, and is kept as
    # its own type where the case has it rather than copied a second time.
    assert manifest["kept"] == {"case": ["case"], "msh": ["case/part.msh"]}
    assert not (record / "part.msh").exists()
    # The whole case, as the run left it - the mesh, the times, the dictionaries.
    for relative in ("constant/polyMesh/points", "constant/polyMesh/neighbour", "7/U", "7/p", "0", "3"):
        assert (record / "case" / relative).exists(), relative
    assert (record / "case" / "part.msh").read_text().startswith("$MeshFormat")


@pytest.mark.record
def test_a_mesh_file_outside_the_case_is_kept_as_it_is(case, tmp_path):
    msh = tmp_path / "elsewhere.msh"
    msh.write_text("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
    record = tmp_path / "record"
    assert foam.keep({"record": str(record)}, case, str(msh)) == ["case", "msh"]
    assert json.loads((record / "record.json").read_text())["kept"]["msh"] == ["elsewhere.msh"]
    assert (record / "elsewhere.msh").is_file()


@pytest.mark.record
def test_the_velocity_and_the_pressure_are_handed_over_per_face_in_m_s_and_pa(case, tmp_path):
    notes = []
    _manifest, loaded = _written(case, tmp_path / "record", {"max_velocity": 50.0}, notes)
    assert not notes and not loaded.problems
    assert {name: (f["unit"], f["kind"], f["location"]) for name, f in loaded.fields.items()} == {
        "velocity": ("m/s", "vector", "face"),
        "pressure": ("Pa", "scalar", "face"),
    }
    # What simpleFoam's kinematic 'p' is, said where a legend reads it.
    assert loaded.field("pressure")["quantity"] == "static pressure relative to the outlets (kinematic p times density)"
    assert loaded.field("velocity")["quantity"] == "velocity"
    # The boundary surface: four points of the mesh, each once, in metres; three triangles.
    assert loaded.count == 4 and len(loaded.triangles) == 9
    # A value per triangle, its cell's: the quad's two triangles are cell 0's, the last cell 1's.
    assert cae_result.scalars(loaded, "pressure", 0) == pytest.approx([90.0, 90.0, 180.0])
    assert cae_result.scalars(loaded, "velocity", 0) == pytest.approx([1.0, 1.0, 2.0])
    # The vectors as OpenFOAM wrote them, in the part's frame, once read back.
    assert _cell_data(loaded, "velocity") == pytest.approx([1, 0, 0, 1, 0, 0, 0, 2, 0])
    # What a picture shows unless asked: the pressure, as this package always drew.
    assert loaded.default == {"field": "pressure", "range": "auto"}
    # One step, saying nothing: a steady flow.
    assert loaded.step_numbers() == [0]


@pytest.mark.record
def test_the_speed_allowed_is_the_result_s_limit_with_its_peak_and_where_it_is(case, tmp_path):
    _manifest, loaded = _written(case, tmp_path / "record", {"max_velocity": 1.5}, [])
    (limit,) = loaded.limits
    assert (limit["field"], limit["unit"], limit["quantity"], limit["name"]) == (
        "velocity",
        "m/s",
        "speed",
        "speed allowed",
    )
    assert (limit["threshold"], limit["peak"], limit["held"]) == (1.5, 2.0, False)
    # Cell 1, the fast one, in millimetres in the part's frame.
    assert limit["at"] == pytest.approx([1000 / 3, 1000 / 3, 1000 / 6])
    # Over every cell, where what is drawn is the boundary's faces: the legend
    # says where the peak is instead.
    assert limit["where"] == "inside the flow"
    # 'pc cae render --range allowable' draws up to it.
    _model, scale = cae_result.coloured(loaded, field="velocity", span="allowable")
    assert (scale["low"], scale["high"], scale["range"]) == (0.0, 1.5, "allowable")


@pytest.mark.record
def test_the_lowest_flow_rate_allowed_is_a_floor_of_the_run(case, tmp_path):
    """No field holds a flow rate, and no colour shows one: a limit of the run, said as the floor it is."""
    velocities, pressures, peak, at = _solved(case)
    record = tmp_path / "record"
    foam.keep(
        {"record": str(record)},
        case,
        os.path.join(case, "part.msh"),
        result=lambda kept: cfd_openfoam._result(
            kept, case, velocities, pressures, peak, at, {"min_flow_rate": 1e-3}, [], flow=2.5e-3
        ),
    )
    (limit,) = cae_result.load((record / "result.glb").read_bytes()).limits
    assert "field" not in limit
    assert (limit["of"], limit["quantity"], limit["unit"], limit["name"]) == (
        "run",
        "flow rate",
        "m^3/s",
        "lowest flow rate allowed",
    )
    assert (limit["bound"], limit["threshold"], limit["peak"], limit["held"]) == ("lower", 1e-3, 2.5e-3, True)


def _process_over(case, monkeypatch, tmp_path, **parameters):
    """'process()' run end to end over the canned case: gmsh and OpenFOAM stood in, everything else this package's.

    What simpleFoam leaves at time 7 is the canned case's ('_solved'); the
    applications return what they would print, simpleFoam that it settled.
    """
    monkeypatch.setattr(foam, "kept_in", lambda _made: case)

    class Meshed:
        unmatched = []

    def mesh(request, groups, size=0.05, order=1, rest=None, files=()):
        with open(files[0], "w") as f:
            f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        return Meshed()

    ran = []

    def run(where, application, *arguments, log=None):
        ran.append(application)
        return "Time = 7\n\nSIMPLE solution converged in 7 iterations\n\nEnd\n" if application == "simpleFoam" else ""

    monkeypatch.setattr(support, "mesh", mesh)
    monkeypatch.setattr(foam, "run", run)
    request = {
        "boundary": [
            {"port": "inlet", "load": 0.005, "area": 100.0, "faces": [{"index": 0}]},
            {"port": "outlet", "outlet": True, "area": 100.0, "faces": [{"index": 1}]},
        ],
        "viscosity": 0.1,
        "record": str(tmp_path / "record"),
        **parameters,
    }
    result = cfd_openfoam.process(str(tmp_path / "pipe.glb"), request)
    assert ran == ["gmshToFoam", "polyDualMesh", "simpleFoam"]
    return result


@pytest.mark.record
@pytest.mark.parametrize("density", [1000.0, 900.0])
def test_a_run_hands_over_simplefoam_s_kinematic_p_times_the_density_in_pa(case, monkeypatch, tmp_path, density):
    """simpleFoam's 'p' is a pressure over the density; what a run hands over is it times the density, in Pa.

    Over the canned case, through 'process()' itself: the multiplication is
    this package's own, not a test's - which is what the other tests of the
    result, handed pressures already in Pa ('_solved'), do not check.
    """
    _solved(case, pressure="0.1 0.2")
    result = _process_over(case, monkeypatch, tmp_path, density=density)
    assert result["success"], result.get("exception")
    loaded = cae_result.load((tmp_path / "record" / "result.glb").read_bytes())
    assert loaded.field("pressure")["unit"] == "Pa"
    # 0.1 and 0.2 m^2/s^2 in the two cells; the quad's two triangles are cell 0's, the last cell 1's.
    assert cae_result.scalars(loaded, "pressure", 0) == pytest.approx([0.1 * density, 0.1 * density, 0.2 * density])


@pytest.mark.record
def test_the_summary_writes_its_numbers_as_the_legend_does(case, monkeypatch, tmp_path):
    """'cae_support.figures', as PartCAD's legend writes them: 12350 m/s, not '1.235e+04 m/s' (review K10)."""
    _solved(case, velocity="(12345.6 0 0) (0 2 0)")
    result = _process_over(case, monkeypatch, tmp_path, density=1000.0)
    assert result["success"], result.get("exception")
    assert result["notes"] == [
        "Flow rate 0.0025 m^3/s (150 L/min), mean outlet speed 25 m/s, peak speed 12350 m/s, Reynolds number 2820, "
        "driven by 50 Pa, over 2 cells, steady after 7 iterations"
    ]


@pytest.mark.record
@pytest.mark.parametrize(
    "limits, named",
    [
        ({"max_velocity": "fast"}, "'max_velocity' is 'fast', which is not a number"),
        ({"max_velocity": float("inf")}, "'max_velocity' is inf, which is not a finite number"),
        ({"min_flow_rate": True}, "'min_flow_rate' is True, which is not a number"),
    ],
)
def test_a_limit_that_is_no_number_is_refused_before_anything_is_meshed(monkeypatch, tmp_path, limits, named):
    """PartCAD's one conversion of a run's limits ('cae_support.numbers'), before the mesh: a sentence, not a pass."""

    def meshed(*args, **kwargs):
        raise AssertionError("meshed a part whose limits were refused")

    monkeypatch.setattr(support, "mesh", meshed)
    request = {
        "boundary": [
            {"port": "inlet", "load": 0.005, "area": 100.0, "faces": [{"index": 0}]},
            {"port": "outlet", "outlet": True, "area": 100.0, "faces": [{"index": 1}]},
        ],
        **limits,
    }
    result = cfd_openfoam.process(str(tmp_path / "pipe.glb"), request)
    assert result["success"] is False
    assert result["exception"].startswith(named), result["exception"]


@pytest.mark.record
def test_without_max_velocity_there_is_no_limit(case, tmp_path):
    _manifest, loaded = _written(case, tmp_path / "record", {}, [])
    assert loaded.limits == []


@pytest.mark.record
def test_a_field_with_a_value_that_is_not_finite_is_left_out_and_said(case, tmp_path):
    notes = []
    _manifest, loaded = _written(case, tmp_path / "record", {"max_velocity": 50.0}, notes, velocity="(1 0 0) (nan 0 0)")
    assert set(loaded.fields) == {"pressure"}
    assert notes == [
        "'velocity' is not a finite number in 1 of the 2 cells at the boundary, so the result is handed over without it"
    ]
    # A peak that is not a number is no limit's peak: nothing to say it held.
    assert loaded.limits == []
    assert loaded.default["field"] == "pressure"


@pytest.mark.record
def test_with_its_pressure_left_out_a_picture_shows_the_velocity(case, tmp_path):
    notes = []
    _manifest, loaded = _written(case, tmp_path / "record", {}, notes, pressure="0.1 -nan")
    assert set(loaded.fields) == {"velocity"}
    assert "'pressure' is not a finite number in 1 of the 2 cells" in notes[0]
    assert loaded.default["field"] == "velocity"


@pytest.mark.record
def test_a_result_is_refused_without_a_record_to_write_it_into(case):
    with pytest.raises(support.ToolFailed, match="no record to write its result into"):
        foam.keep({}, case, os.path.join(case, "part.msh"), result=lambda kept: None)
    # With nothing to hand over, a run outside PartCAD keeps nothing and says nothing.
    assert foam.keep({}, case, os.path.join(case, "part.msh")) == []


@pytest.mark.record
def test_only_what_the_run_wrote_is_kept(case, tmp_path):
    """A run that wrote no mesh file keeps none: the type is said to be missing when it is asked for, not faked."""
    kept = foam.keep({"record": str(tmp_path / "record")}, case, os.path.join(case, "part.msh"))
    assert kept == ["case"]


def _declaration():
    import yaml

    return yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml")))


def test_the_kept_types_are_declared_the_case_as_a_directory():
    keeps = _declaration()["cae"]["cfd"]["keeps"]
    assert sorted(keeps) == sorted([foam.CASE, foam.MSH])
    assert keeps["case"]["directory"] is True
    assert all(spec["desc"] for spec in keeps.values())


def test_scale_to_allowable_is_no_parameter_and_the_type_has_a_nickname():
    cfd = _declaration()["cae"]["cfd"]
    assert "scale_to_allowable" not in cfd
    assert cfd["nickname"] == "OpenFOAM"


def test_partcad_floor_is_one_lower_bound_set_when_partcad_s_change_is_released():
    """The release with what this needs is the one PartCAD's change is merged as, and is set then, as the last step.

    Until then the floor is one a checkout of that change satisfies, and no
    number here pins it: a number in a test is one more place to forget.
    """
    import re

    import yaml

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "partcad.yaml"), encoding="utf-8") as f:
        text = f.read()
    assert re.fullmatch(r">=\d+\.\d+\.\d+", yaml.safe_load(text)["partcad"])
    said = " ".join(line.lstrip("# ") for line in text[: text.index("\npartcad:")].splitlines()[-8:])
    assert "set when PartCAD's change is released" in " ".join(said.split())


def test_no_model_is_drawn_here():
    """PartCAD colours the result: the package's own glTF writer is gone, and so is every call of it."""
    for name in ("cfd_openfoam.py", "openfoam_common.py"):
        source = open(os.path.join(os.path.dirname(__file__), name)).read()
        assert "write_glb" not in source, name


def _openfoam_here():
    try:
        foam.environment()
        return True
    except support.ToolMissing:
        return False


def _pipe(inlet=None, **parameters):
    """The example's pipe: 5 mN through a 10x100 mm bore of a light oil, prepared as PartCAD hands it over."""
    build123d = import_needed("build123d")
    import_needed("gmsh")

    def disc(z):
        plane = build123d.Plane(origin=(0, 0, z), z_dir=(0, 0, 1))
        return [(plane * build123d.make_face(build123d.Circle(5))).wrapped]

    request = {
        "analysis": "cfd",
        "wrapped": build123d.Cylinder(5, 100).wrapped,
        "boundary": [
            {
                "port": "inlet",
                "location": [[0, 0, -50], [0, 0, 1], 0],
                "sketch": disc(-50),
                **(inlet or {"load": 0.005}),
            },
            {"port": "outlet", "location": [[0, 0, 50], [0, 0, 1], 0], "sketch": disc(50), "outlet": True},
        ],
        "density": 900,
        "viscosity": 0.1,
        "mesh_size": 0.008,
        **parameters,
    }
    assert support.prepare(request) == []
    return request


# The bore's cross-section, in m^2, and the pressure 5 mN over it drives the
# flow with, in Pa.
BORE = math.pi * 0.005**2
DRIVE = 0.005 / BORE


@pytest.mark.record
@needs(_openfoam_here(), "needs OpenFOAM")
def test_the_example_pipe_reads_hagen_poiseuille(tmp_path):
    """5 mN through a 10x100 mm bore of a light oil: 1.5625 mL/s, laminar."""
    record = tmp_path / "record"
    # With the speed this package's partcad.yaml allows, as PartCAD hands it over.
    request = _pipe(record=str(record), max_velocity=50.0)
    path = str(tmp_path / "pipe.cfd.glb")
    result = cfd_openfoam.process(path, request)
    assert result["success"], result.get("exception")
    assert result["findings"] == []
    # PartCAD writes the model from the record; the script draws nothing.
    assert not os.path.exists(path)

    measured = result["measurements"]
    assert set(measured) == {"flow_rate", "peak_speed", "mean_speed", "pressure_drop", "reynolds"}
    assert all(type(value) is float for value in measured.values())
    expected = 0.005 / (8 * math.pi * 0.1 * 0.1) * BORE
    assert measured["flow_rate"] == pytest.approx(expected, rel=0.02)
    assert measured["mean_speed"] == pytest.approx(measured["flow_rate"] / BORE, rel=1e-6)
    # A parabolic profile's centreline is twice its mean, and a cell centre
    # comes close to the axis.
    assert measured["peak_speed"] == pytest.approx(2 * expected / BORE, rel=0.02)
    # In Pa: simpleFoam's own pressure is this over the oil's 900 kg/m^3.
    assert measured["pressure_drop"] == pytest.approx(DRIVE, rel=1e-6)
    assert measured["reynolds"] == pytest.approx(900 * measured["mean_speed"] * 0.01 / 0.1, rel=1e-6)

    # The summary says the same numbers, as a note: a run that went fine is not a warning.
    assert not result.get("warnings")
    assert "Flow rate %s m^3/s" % support.figures(measured["flow_rate"], 4) in result["notes"][0]
    assert len(result["notes"]) == 1

    # What it keeps: the case, whole - its mesh, the steady state it reached
    # and each application's log - and gmsh's mesh.
    manifest = json.loads((record / "record.json").read_text())
    assert manifest["kept"] == {"case": ["case"], "msh": ["case/part.msh"]}
    case = record / "case"
    for relative in ("system/controlDict", "constant/polyMesh/faces", "0/U", "log.simpleFoam", "log.polyDualMesh"):
        assert (case / relative).is_file(), relative
    assert [entry for entry in os.listdir(case) if entry not in ("0", "constant", "system") and entry[0].isdigit()]

    # And what it worked out, as PartCAD reads it back.
    loaded = cae_result.load((record / "result.glb").read_bytes())
    assert not loaded.problems
    assert {name: (f["unit"], f["kind"], f["location"]) for name, f in loaded.fields.items()} == {
        "velocity": ("m/s", "vector", "face"),
        "pressure": ("Pa", "scalar", "face"),
    }
    assert loaded.default == {"field": "pressure", "range": "auto"}
    # On the boundary, from the inlet's drive down to the outlet's nought; in Pa, not over the density.
    pressure = cae_result.scalars(loaded, "pressure", 0)
    assert max(pressure) == pytest.approx(DRIVE, rel=0.1) and min(pressure) == pytest.approx(0.0, abs=0.1 * DRIVE)
    # The surface is the bore's, in metres: 10 mm across, 100 mm long.
    xs, zs = loaded.points[0::3], loaded.points[1::3]
    assert max(xs) - min(xs) == pytest.approx(0.01, rel=0.02) and max(zs) - min(zs) == pytest.approx(0.1, rel=1e-6)
    # The speed allowed, with the peak the verdict judged and where it is: on
    # the axis, inside the bore, in millimetres.
    (limit,) = loaded.limits
    assert (limit["field"], limit["threshold"], limit["held"]) == ("velocity", 50.0, True)
    assert limit["peak"] == pytest.approx(measured["peak_speed"])
    x, y, z = limit["at"]
    assert math.hypot(x, y) < 5.0 and -50.0 < z < 50.0


@pytest.mark.record
@needs(_openfoam_here(), "needs OpenFOAM")
@pytest.mark.parametrize("stated", ["flow", "speed"])
def test_a_pipe_that_is_let_so_much_takes_the_pressure_that_would_drive_it(tmp_path, stated):
    """The same pipe the other way round: 1.5625 mL/s, or 19.9 mm/s over its bore, takes the 63.66 Pa back."""
    if stated == "speed" and not hasattr(support, "INSIDE"):
        pytest.skip("needs a partcad that says how much comes in at an inlet whose speed is stated")
    rate = 0.005 / (8 * math.pi * 0.1 * 0.1) * BORE
    request = _pipe({"load": 0.0, stated: rate if stated == "flow" else rate / BORE}, record=str(tmp_path / "record"))
    result = cfd_openfoam.process(str(tmp_path / "pipe.cfd.glb"), request)
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    # Of the mesh's own bore, which is cut into flat sides, so that a speed over it lets a little less in.
    assert measured["flow_rate"] == pytest.approx(rate, rel=1e-3) and result["findings"] == []
    assert measured["pressure_drop"] == pytest.approx(DRIVE, rel=0.02)
    # It comes in as a parabola, and so is nowhere faster than one.
    assert measured["peak_speed"] == pytest.approx(2 * rate / BORE, rel=0.02)
    assert "m^3/s let in" in result["notes"][0]


@pytest.mark.record
@needs(_openfoam_here(), "needs OpenFOAM")
def test_two_pipes_put_together_are_solved_as_the_bore_they_hold(tmp_path):
    """`domain: inside`: two halves of the pipe's wall, whose bore is nobody's part, answer as the bore does."""
    if not hasattr(support, "INSIDE"):
        pytest.skip("needs a partcad that hands over what an assembly encloses")
    build123d = import_needed("build123d")
    half = build123d.extrude(build123d.Circle(7) - build123d.Circle(5), 50)
    whole = build123d.Compound([build123d.Pos(0, 0, -50) * half, half])
    request = _pipe(domain="inside", wrapped=whole.wrapped, record=str(tmp_path / "record"))
    result = cfd_openfoam.process(str(tmp_path / "pipe.cfd.glb"), request)
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    assert measured["flow_rate"] == pytest.approx(0.005 / (8 * math.pi * 0.1 * 0.1) * BORE, rel=0.02)
    assert measured["pressure_drop"] == pytest.approx(DRIVE, rel=1e-6) and result["findings"] == []


@pytest.mark.record
@needs(_openfoam_here(), "needs OpenFOAM")
def test_a_flow_that_did_not_settle_is_a_finding_no_validation_overrules(tmp_path):
    """Three iterations are not a steady state: said so with no 'limit', and the numbers reported all the same."""
    request = _pipe(mesh_size=0.03, iterations=3, record=str(tmp_path / "record"))
    result = cfd_openfoam.process(str(tmp_path / "pipe.cfd.glb"), request)
    assert result["success"], result.get("exception")
    unsettled = [finding for finding in result["findings"] if "did not settle" in finding["message"]]
    assert len(unsettled) == 1
    assert "limit" not in unsettled[0]
    assert result["measurements"]["flow_rate"] > 0
    assert result["measurements"]["pressure_drop"] == pytest.approx(DRIVE, rel=1e-6)
    assert not result.get("warnings")
    assert "steady after" not in result["notes"][0]


def test_every_implementation_says_it_hands_back_its_result_as_values():
    """'result: values': PartCAD colours what it hands back, and takes 'scale_to_allowable' out of its request alone.

    An implementation that does not say so is asked as a package of before was,
    the parameter and all - which is how PartCAD keeps drawing those as they
    drew themselves.
    """
    import yaml

    config = yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml"), encoding="utf-8"))
    declared = {name: impl.get("result") for name, impl in config["cae"].items() if isinstance(impl, dict)}
    assert declared and set(declared.values()) == {"values"}, declared
