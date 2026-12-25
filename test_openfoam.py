#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""What can be checked about this package, with and without OpenFOAM in the room.

Most of it can be checked without: the readers are ASCII parsing of a format
with two spellings of the same list, which is the part most likely to be quietly
wrong; the case writer is text; and a machine with no OpenFOAM, or the other
lineage of it, has to be told what to do rather than shown a traceback.

The last two tests are the analysis itself, on the example's pipe: its
measurements against Hagen-Poiseuille, and a solve given too few iterations to
settle. They run where OpenFOAM, gmsh and build123d all are -- in this
package's image, or on a workstation that has them -- and are skipped elsewhere.

Run with `pytest` from this directory, beside an installed `partcad` (for the
sandbox helpers the script imports; see `conftest.py`).
"""

import math
import os
import re

import pytest

support = pytest.importorskip("cae_support", reason="needs a partcad with wrappers/cae_support.py")

import cfd_openfoam  # noqa: E402
import openfoam_common as foam  # noqa: E402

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
    """Two cells sharing one face, every boundary face in one of two patches."""
    root = str(tmp_path)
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


def test_boundary_surface_paints_each_face_in_its_cell(case):
    vertices, triangles, values = foam.boundary_surface(case, [10.0, 20.0])
    # Face 1 (a quad, cell 0) is two triangles, face 2 (cell 1) one.
    assert len(triangles) == 3
    assert values == [10.0] * 4 + [20.0] * 3
    assert len(vertices) == 7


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
def test_every_finding_of_a_threshold_names_it(request_, peak_speed, flow, limit):
    """What lets a part's own 'validation:' replace it: PartCAD does not fail a validated part over a 'limit'."""
    findings = cfd_openfoam._verdict(peak_speed, flow, request_)
    assert [finding["limit"] for finding in findings] == [limit]


def test_a_finding_that_says_the_numbers_cannot_be_trusted_names_no_limit():
    """Not settling, a flow past laminar, a port on nothing: each fails a part whatever its validation says."""
    findings = cfd_openfoam._validity(None, 5000.0, {"iterations": 10})
    assert len(findings) == 2
    assert "did not settle within 10 iterations" in findings[0]["message"]
    assert "turbulent" in findings[1]["message"]
    findings.append(cfd_openfoam._nothing_covered({"port": "inlet"}))
    assert not any("limit" in finding for finding in findings)
    assert cfd_openfoam._validity(139, 1.78, {}) == []


def test_a_run_that_ran_out_of_iterations_is_told_from_one_that_settled():
    """Both end the same way, exit code and all; only the line saying it settled tells them apart."""
    settled = "Time = 139\n...\n\nSIMPLE solution converged in 139 iterations\n\nEnd\n"
    assert cfd_openfoam._iterations(settled) == 139
    assert cfd_openfoam._iterations("Time = 3\n...\nExecutionTime = 0.2 s\n\nEnd\n") is None


def _openfoam_here():
    try:
        foam.environment()
        return True
    except support.ToolMissing:
        return False


def _pipe(inlet=None, **parameters):
    """The example's pipe: 5 mN through a 10x100 mm bore of a light oil, prepared as PartCAD hands it over."""
    build123d = pytest.importorskip("build123d")
    pytest.importorskip("gmsh")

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


@pytest.mark.skipif(not _openfoam_here(), reason="needs OpenFOAM")
def test_the_example_pipe_reads_hagen_poiseuille(tmp_path):
    """5 mN through a 10x100 mm bore of a light oil: 1.5625 mL/s, laminar."""
    request = _pipe()
    path = str(tmp_path / "pipe.cfd.glb")
    result = cfd_openfoam.process(path, request)
    assert result["success"], result.get("exception")
    assert result["findings"] == []
    assert os.path.getsize(path) > 0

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
    assert "Flow rate %.4g m^3/s" % measured["flow_rate"] in result["notes"][0]


@pytest.mark.skipif(not _openfoam_here(), reason="needs OpenFOAM")
@pytest.mark.parametrize("stated", ["flow", "speed"])
def test_a_pipe_that_is_let_so_much_takes_the_pressure_that_would_drive_it(tmp_path, stated):
    """The same pipe the other way round: 1.5625 mL/s, or 19.9 mm/s over its bore, takes the 63.66 Pa back."""
    rate = 0.005 / (8 * math.pi * 0.1 * 0.1) * BORE
    request = _pipe({"load": 0.0, stated: rate if stated == "flow" else rate / BORE})
    result = cfd_openfoam.process(str(tmp_path / "pipe.cfd.glb"), request)
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    # Of the mesh's own bore, which is cut into flat sides, so that a speed over it lets a little less in.
    assert measured["flow_rate"] == pytest.approx(rate, rel=1e-3) and result["findings"] == []
    assert measured["pressure_drop"] == pytest.approx(DRIVE, rel=0.02)
    # It comes in as a parabola, and so is nowhere faster than one.
    assert measured["peak_speed"] == pytest.approx(2 * rate / BORE, rel=0.02)
    assert "m^3/s let in" in result["notes"][0]


@pytest.mark.skipif(not _openfoam_here(), reason="needs OpenFOAM")
def test_two_pipes_put_together_are_solved_as_the_bore_they_hold(tmp_path):
    """`domain: inside`: two halves of the pipe's wall, whose bore is nobody's part, answer as the bore does."""
    if not hasattr(support, "INSIDE"):
        pytest.skip("needs a partcad that hands over what an assembly encloses")
    build123d = pytest.importorskip("build123d")
    half = build123d.extrude(build123d.Circle(7) - build123d.Circle(5), 50)
    whole = build123d.Compound([build123d.Pos(0, 0, -50) * half, half])
    result = cfd_openfoam.process(str(tmp_path / "pipe.cfd.glb"), _pipe(domain="inside", wrapped=whole.wrapped))
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    assert measured["flow_rate"] == pytest.approx(0.005 / (8 * math.pi * 0.1 * 0.1) * BORE, rel=0.02)
    assert measured["pressure_drop"] == pytest.approx(DRIVE, rel=1e-6) and result["findings"] == []


@pytest.mark.skipif(not _openfoam_here(), reason="needs OpenFOAM")
def test_a_flow_that_did_not_settle_is_a_finding_no_validation_overrules(tmp_path):
    """Three iterations are not a steady state: said so with no 'limit', and the numbers reported all the same."""
    request = _pipe(mesh_size=0.03, iterations=3)
    result = cfd_openfoam.process(str(tmp_path / "pipe.cfd.glb"), request)
    assert result["success"], result.get("exception")
    unsettled = [finding for finding in result["findings"] if "did not settle" in finding["message"]]
    assert len(unsettled) == 1
    assert "limit" not in unsettled[0]
    assert result["measurements"]["flow_rate"] > 0
    assert result["measurements"]["pressure_drop"] == pytest.approx(DRIVE, rel=1e-6)
    assert not result.get("warnings")
    assert "steady after" not in result["notes"][0]
