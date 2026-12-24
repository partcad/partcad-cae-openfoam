#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""A flow around an object: what can be checked by hand, and - where OpenFOAM is - flows that are really solved.

The solved ones are coarse, to be minutes of nobody's time: they hold the answer to
what has to be true of any mesh - the force is the one on the surface that is drawn,
a stream from another side is the same flow with the object turned, what stands
behind something is sheltered - and to a published drag coefficient, loosely. What a
finer mesh gives is in README.md.
"""

import math

import pytest

np = pytest.importorskip("numpy")
support = pytest.importorskip("cae_support", reason="needs a partcad with wrappers/cae_support.py")
flow_shape = pytest.importorskip("flow_shape", reason="needs a partcad with wrappers/flow_shape.py")

import around_openfoam as around  # noqa: E402
import openfoam_common as foam  # noqa: E402

AIR = {"material": "//:air", "density": 1.225, "viscosity": 1.81e-5}


def box(low, high):
    pytest.importorskip("OCP", reason="needs the CAD kernel PartCAD's sandboxes have")
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.gp import gp_Pnt

    return BRepPrimAPI_MakeBox(gp_Pnt(*low), gp_Pnt(*high)).Shape()


def assembly(*shapes):
    from OCP.BRep import BRep_Builder
    from OCP.TopoDS import TopoDS_Compound

    whole, builder = TopoDS_Compound(), BRep_Builder()
    builder.MakeCompound(whole)
    for shape in shapes:
        builder.Add(whole, shape)
    return whole


def asked(shape, direction=(1.0, 0.0, 0.0), speed=10.0, ground=None, point=(0.0, 0.0, 0.0), **more):
    """What PartCAD hands over for one point of a scenario."""
    world = {"gravity": [0.0, 0.0, -9.81], "medium": dict(AIR)}
    if ground is not None:
        world["ground"] = {"height": 0.0}
        more["ground"] = ground
    silhouette = flow_shape.silhouette(flow_shape.triangles_of(shape), direction, [0, 0, 1])
    return {
        "wrapped": shape,
        "world": world,
        "stream": {"speed": speed, "direction": list(direction)},
        "silhouette": silhouette,
        "reference": {"area": 1.0, "length": silhouette["length"] * 1e-3, "point": list(point)},
        "mesh_size": 0.1,
        "iterations_around": 300,
        **more,
    }


def coefficient(answer, request):
    """The drag over the stream's pressure and the object's shadow."""
    pressing = 0.5 * AIR["density"] * request["stream"]["speed"] ** 2 * request["silhouette"]["area"] * 1e-6
    return float(np.dot(answer["measurements"]["force"], request["stream"]["direction"])) / pressing


# --- By hand -----------------------------------------------------------------


def test_the_box_is_lined_up_with_the_stream():
    turn = around.axes_of([0.0, 1.0, 0.0], [0.0, 0.0, 1.0])
    assert turn @ np.asarray([0.0, 5.0, 0.0]) == pytest.approx([5, 0, 0])
    assert turn @ np.asarray([0.0, 0.0, 2.0]) == pytest.approx([0, 0, 2])
    # A rotation and no mirror, whichever way it goes.
    for direction in ([1, 0, 0], [-1, 2, 0], [1, 1, 1]):
        assert np.linalg.det(around.axes_of(direction, [0.0, 0.0, 1.0])) == pytest.approx(1.0)
    with pytest.raises(support.ToolFailed, match="straight along the world's up"):
        around.axes_of([0, 0, 1], [0.0, 0.0, 1.0])
    assert around.up_of({"gravity": [0, -9.81, 0]}) == pytest.approx([0, 1, 0])
    assert around.up_of({}) == pytest.approx([0, 0, 1])


def test_the_box_has_room_for_the_object_and_for_what_is_beside_it():
    low, high = np.asarray([0.0, 0.0, 0.0]), np.asarray([1.0, 2.0, 1.0])
    open_air = around.Box(low, high, (low, high), None, 0.1)
    assert open_air.low == pytest.approx([-10, -10, -10]) and open_air.high == pytest.approx([21, 12, 11])
    stands = around.Box(low, high, (low, np.asarray([1.0, 2.0, 30.0])), 0.0, 0.1)
    assert stands.low[2] == 0.0 and stands.high[2] == 32.0


def test_how_far_a_force_still_moves_is_over_what_the_stream_presses_with():
    mean, moved = around.settled([[1.0, 0, 0], [1.0, 0, 0], [3.0, 0, 0], [3.0, 0, 0]], 10.0)
    assert mean == pytest.approx([2, 0, 0]) and moved == pytest.approx(0.2)


def test_a_surface_is_written_as_one_named_solid(tmp_path):
    path = str(tmp_path / "s" / "x.stl")
    around.write_stl(
        path, "x", np.asarray([[[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 0, 0], [0, 0, 0], [0, 1, 0]]], float)
    )
    with open(path) as f:
        text = f.read()
    # And without the triangle that has no area.
    assert text.startswith("solid x\n") and text.endswith("endsolid x\n") and text.count("facet normal 0 0 1") == 1


@pytest.mark.parametrize(
    "change, said",
    [
        ({"direction": (math.cos(0.1), 0.0, math.sin(0.1)), "ground": "fixed"}, "goes into the ground"),
        ({"bodies": ["a", "b"]}, "has 2 members"),
    ],
)
def test_what_cannot_be_solved_is_said(tmp_path, change, said):
    request = asked(assembly(box((0, 0, 0), (100, 100, 100))), **change)
    with pytest.raises(support.ToolFailed, match=said):
        around.analyse(request, str(tmp_path), None)


def test_a_fluid_with_no_viscosity_is_said(tmp_path):
    request = asked(box((0, 0, 0), (100, 100, 100)))
    del request["world"]["medium"]["viscosity"]
    with pytest.raises(support.ToolFailed, match="'//:air' states no 'viscosity'"):
        around.analyse(request, str(tmp_path), None)


# --- Solved ------------------------------------------------------------------


@pytest.fixture
def solve(tmp_path):
    try:
        foam.find_bashrc()
    except support.ToolMissing as e:
        pytest.skip("no OpenFOAM here: %s" % e)

    def run(request):
        surface = []
        answer = around.analyse(request, str(tmp_path), lambda *each: surface.append(each))
        return answer, surface[0]

    return run


def test_a_cube_in_free_air(solve):
    request = asked(box((-500, -500, -500), (500, 500, 500)))
    answer, (points, triangles, pressure) = solve(request)
    # 1.05 (Hoerner, Fluid-Dynamic Drag, 1965, p. 3-17), on a coarse mesh: README.md has the finer ones.
    assert coefficient(answer, request) == pytest.approx(1.05, abs=0.15)
    force = np.asarray(answer["measurements"]["force"])
    assert abs(force[1:]).max() < 0.02 * force[0]
    # What is drawn is what was solved: the pressure on it, added up, is the force but for a little friction.
    corners = points[triangles]
    areas = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]) / 2.0
    assert -(areas * pressure[:, None]).sum(axis=0)[0] == pytest.approx(force[0], rel=0.01)
    assert np.linalg.norm(areas, axis=1).sum() == pytest.approx(6.0, rel=0.02)
    # The stream stops at the middle of the face it meets.
    assert answer["measurements"]["peak_pressure"] == pytest.approx(0.5 * 1.225 * 100, rel=0.06)
    assert 0.1 < answer["quality"]["blockage"] < 5 and answer["quality"]["cells"] > 1000


def test_a_stream_from_another_side_is_the_same_flow(solve):
    sign = box((-20, -300, 0), (20, 300, 500))
    turned = box((-300, -20, 0), (300, 20, 500))
    one, _ = solve(asked(sign, ground="fixed", point=(0, 0, 250)))
    other, _ = solve(asked(turned, (0.0, 1.0, 0.0), ground="fixed", point=(0, 0, 250)))
    assert other["measurements"]["force"][1] == pytest.approx(one["measurements"]["force"][0], rel=1e-3)
    assert other["measurements"]["moment"][0] == pytest.approx(-one["measurements"]["moment"][1], rel=0.02, abs=0.02)


def test_the_members_forces_are_the_whole_s_and_the_sheltered_one_bears_less(solve):
    pair = assembly(box((0, -250, 0), (50, 250, 500)), box((300, -100, 0), (350, 100, 200)))
    answer, _ = solve(asked(pair, ground="fixed", bodies=["wall", "post"]))
    found = answer["measurements"]
    borne = {name: np.asarray(each["force"]) for name, each in found["bodies"].items()}
    assert borne["wall"] + borne["post"] == pytest.approx(found["force"], abs=1e-6)
    moments = sum(np.asarray(each["moment"]) for each in found["bodies"].values())
    assert moments == pytest.approx(found["moment"], abs=1e-6)
    # Behind a wall of over six times its shadow, the stream comes back at it if anything.
    assert borne["post"][0] < 0.05 * borne["wall"][0]


def test_what_else_is_in_the_scene_shelters_the_object_and_is_not_measured(solve):
    post = box((300, -100, 0), (350, 100, 200))
    alone, _ = solve(asked(post, ground="fixed"))
    request = asked(post, ground="fixed", surroundings=box((0, -250, 0), (50, 250, 500)))
    behind, _ = solve(request)
    assert coefficient(alone, request) > 0.8
    assert coefficient(behind, request) < 0.3


def test_a_ground_that_moves_with_the_stream(solve):
    van = box((0, -100, 40), (400, 100, 240))
    still, _ = solve(asked(van, ground="fixed"))
    moving, _ = solve(asked(van, ground="moving"))
    # More of the stream goes under it over a road that does not hold it back, which is another answer.
    assert moving["measurements"]["force"] != pytest.approx(still["measurements"]["force"], rel=1e-3)
    assert moving["measurements"]["force"][0] > 0


def test_a_slow_stream_is_laminar(solve):
    answer, _ = solve(asked(box((-5, -5, -5), (5, 5, 5)), speed=0.1))
    assert "laminar" in answer["notes"][0] and "y_plus" not in answer["quality"]


def test_a_case_kept_from_before_is_not_added_to(solve):
    request = asked(box((-50, -50, -50), (50, 50, 50)), iterations_around=60)
    first, _ = solve(request)
    again, _ = solve(request)
    assert again["measurements"]["force"] == pytest.approx(first["measurements"]["force"])
    assert again["quality"]["cells"] == first["quality"]["cells"]
