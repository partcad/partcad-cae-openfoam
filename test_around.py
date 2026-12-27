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

import json
import math
import os

import pytest

from conftest import import_needed, missing  # noqa: E402

np = pytest.importorskip("numpy")
support = pytest.importorskip("cae_support", reason="needs a partcad with wrappers/cae_support.py")
flow_shape = pytest.importorskip("flow_shape", reason="needs a partcad with wrappers/flow_shape.py")

import around_mesh as mesh  # noqa: E402
import around_openfoam as around  # noqa: E402
import cfd_openfoam  # noqa: E402
import openfoam_common as foam  # noqa: E402

AIR = {"material": "//:air", "density": 1.225, "viscosity": 1.81e-5}


def box(low, high):
    import_needed("OCP")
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
        # A mesh to be quick with: that it is too coarse to believe is a test of its own.
        "cells_across": 1,
        "thin_levels": 0,
        "mesh_study": False,
        **more,
    }


def triangles(low, high, metres=1e-3):
    return flow_shape.triangles_of(box(low, high)) * metres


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


def boxed(low, high, everything=None, floor=None, mesh_size=0.05, size=None, whole=None):
    low, high = np.asarray(low, float), np.asarray(high, float)
    everything = tuple(np.asarray(each, float) for each in everything or (low, high))
    size = size or float((high - low).max())
    whole = whole or float((everything[1] - everything[0]).max())
    return mesh.Box(low, high, everything, floor, size, whole, mesh_size)


def test_the_box_has_room_for_everything_in_the_flow_and_not_for_the_object_alone():
    alone = boxed([0, 0, 0], [1, 2, 1])
    assert alone.low == pytest.approx([-10, -10, -10])
    assert alone.high[0] >= 21 and alone.high[1] >= 12 and alone.high[2] >= 11
    # A chair of a metre, 2 m behind a house of ten: the inlet is as far ahead of the house as the house is large.
    beside = boxed([2, 0, 0], [3, 1, 1], ([-10, -5, 0], [3, 5, 6]), floor=0.0)
    assert beside.low == pytest.approx([-75, -70, 0]) and beside.high[0] >= 133 and beside.high[2] >= 71
    # And the chair has the same cells as it has alone: only the world's are the house's.
    assert beside.cell(beside.level) <= 0.05 and beside.cell(beside.level) > 0.025
    assert beside.base == pytest.approx(0.4 * 13)


def test_a_finer_setting_never_gives_a_coarser_world_or_a_coarser_object():
    settings = [0.2, 0.1, 0.07, 0.05, 0.035, 0.025, 0.02, 0.015, 0.0125, 0.01, 0.005]
    boxes = [boxed([0, 0, 0], [1, 1, 1], mesh_size=each) for each in settings]
    for setting, box_, finer in zip(settings, boxes, boxes[1:]):
        assert finer.base == box_.base and finer.cell(finer.level) <= box_.cell(box_.level) <= setting * (1 + 1e-9)


def test_every_point_of_a_sweep_has_the_same_cells():
    shape = box((-500, -500, 0), (500, 500, 1000))
    cells = set()
    for yaw in (0, 20, 45, 90):
        turn = math.radians(yaw)
        case = around.Case(asked(shape, (math.cos(turn), math.sin(turn), 0.0), ground="fixed"))
        found = case.box(0.05)
        cells.add((round(found.base, 9), round(found.cell(found.level), 9)))
        # And cubes, whatever the box had to be stretched to.
        assert [(b - a) / n for a, b, n in zip(found.low, found.high, found.cells)] == pytest.approx([found.base] * 3)
    assert len(cells) == 1


def test_all_that_stands_in_the_stream_is_in_the_blockage(monkeypatch):
    post, wall = box((3000, -100, 0), (3050, 100, 200)), box((0, -2500, 0), (50, 2500, 2000))
    alone, beside = around.Case(asked(post, ground="fixed")), around.Case(
        asked(post, ground="fixed", surroundings=wall)
    )
    alone.box(0.1), beside.box(0.1)
    # 10 m^2 of wall, in front of the post: its shadow is all there is. 5 m is how large it all is.
    assert beside.shadow == pytest.approx(10.0, rel=1e-3)
    assert beside.blockage == pytest.approx(10.0 / (56 * 28), rel=0.1) and alone.shadow == pytest.approx(0.04, rel=1e-3)
    # Refused past 5 %, which a box this roomy never comes to by itself: with the sides brought in, it does.
    monkeypatch.setattr(mesh, "ASIDE", 0.2)
    with pytest.raises(support.ToolFailed, match="What stands in the stream fills [0-9.]+ % of it"):
        around.Case(asked(post, ground="fixed", surroundings=wall)).box(0.1)


def test_what_is_thin_and_what_is_narrow_is_measured():
    parts = {"body0": triangles((0, 0, 100), (400, 400, 120)), "body1": triangles((0, 0, 0), (40, 40, 100))}
    survey = mesh.Survey(parts, {}, 0.0)
    assert survey.thick["body0"] == pytest.approx(0.020) and survey.thick["body1"] == pytest.approx(0.040)
    # The leg touches the seat and the ground, and neither is a gap: what is under the seat is.
    assert survey.gap[0] == pytest.approx(0.100, rel=1e-6) and survey.gap[1] == ("body0", "the ground")
    assert survey.gap[2] and not survey.hidden
    # Between two members, and none where nothing faces anything.
    parts = {"body0": triangles((0, 0, 0), (100, 100, 100)), "body1": triangles((107, 0, 0), (200, 100, 100))}
    found = mesh.Survey(parts, {}, None).gap
    assert found[0] == pytest.approx(0.007) and set(found[1]) == {"body0", "body1"} and not found[2]
    assert mesh.Survey({"object": triangles((0, 0, 0), (100, 100, 100))}, {}, None).gap is None
    # What stands beside the object is a side of a gap as much.
    found = mesh.Survey(
        {"object": triangles((0, 0, 0), (100, 100, 100))},
        {"surroundings": triangles((105, 0, 0), (200, 100, 100))},
        None,
    ).gap
    assert found[0] == pytest.approx(0.005) and found[1] == ("object", "surroundings")


def test_a_hollow_no_stream_comes_into_is_no_thinner_than_it_is_wide():
    outside, inside = triangles((0, 0, 0), (120, 120, 2000)), triangles((4, 4, 10), (116, 116, 1990))
    closed = np.concatenate([outside, inside[:, ::-1]])
    found = mesh.without_cavities(closed)
    assert len(found) == len(outside) and found == pytest.approx(outside)
    assert mesh.Survey({"object": found}, {}, None).thick["object"] == pytest.approx(0.120)
    # Two solids beside each other are both there, and one inside the other as a solid is too.
    beside = np.concatenate([outside, triangles((500, 0, 0), (600, 100, 100)), inside])
    assert len(mesh.without_cavities(beside)) == len(beside)
    # An open tube is one surface, and the stream goes through it.
    open_ = np.concatenate([outside[abs(outside[:, :, 2].mean(axis=1) - 1.0) < 0.9]])
    assert len(mesh.without_cavities(open_)) == len(open_)


def test_thin_members_have_cells_of_their_own_and_too_few_are_told():
    names = {"body0": "seat", "body1": "leg"}
    parts = {"body0": triangles((0, 0, 100), (400, 400, 120)), "body1": triangles((0, 0, 0), (40, 40, 100))}
    survey = mesh.Survey(parts, {}, 0.0)
    box_ = boxed([0, 0, 0], [0.4, 0.4, 0.12], floor=0.0, mesh_size=0.05)
    assert box_.cell(box_.level) == pytest.approx(0.020)
    box_.resolve(survey, 3, 2)
    assert box_.cell(box_.levels["body0"]) == pytest.approx(0.005) and box_.cell(box_.levels["body1"]) == pytest.approx(
        0.01
    )
    assert box_.unresolved(survey, 3, names) == []
    # As far as it may go, and no further: what is left is said, the worst first.
    box_.resolve(survey, 3, 1)
    ((what, cells),) = box_.unresolved(survey, 3, names)
    assert what == "seat, 20 mm thick" and cells == pytest.approx(2.0)
    # A narrow gap over the floor has its own as well.
    low = mesh.Survey({"object": triangles((0, 0, 10), (400, 400, 300))}, {}, 0.0)
    box_ = boxed([0, 0, 0.01], [0.4, 0.4, 0.3], floor=0.0, mesh_size=0.05)
    box_.resolve(low, 3, 2)
    assert box_.under[0] == pytest.approx(0.010) and box_.cell(box_.under[1]) == pytest.approx(0.005)
    ((what, cells),) = box_.unresolved(low, 3, {})
    assert what == "the gap of 10 mm between the object and the ground" and cells == pytest.approx(2.0)


def test_a_gap_that_is_not_over_the_ground_has_cells_of_its_own_too(tmp_path):
    names = {"body0": "door", "body1": "frame", "surroundings": "what stands beside it"}
    parts = {"body0": triangles((0, 0, 0), (400, 400, 400)), "body1": triangles((410, 0, 0), (810, 400, 400))}
    survey = mesh.Survey(parts, {}, None)
    box_ = boxed([0, 0, 0], [0.81, 0.4, 0.4], mesh_size=0.05)
    assert box_.cell(box_.level) == pytest.approx(0.0405)
    box_.resolve(survey, 3, 4)
    one = survey.gap[1][0]
    assert box_.narrow == (one, pytest.approx(0.010), box_.level + 4) and box_.under is None
    assert box_.cell(box_.levels[one]) == pytest.approx(0.0405 / 16) and box_.unresolved(survey, 3, names) == []
    # The other side of it keeps its own cells, but for those that are in the gap.
    assert box_.levels[({"body0", "body1"} - {one}).pop()] == box_.level
    mesh.write_dictionaries(str(tmp_path), box_, {"body0": "body0.stl", "body1": "body1.stl"})
    with open(tmp_path / "system" / "snappyHexMeshDict") as f:
        written = f.read()
    assert "%s { mode distance; levels ((0.01 %d)); }" % (one, box_.level + 4) in written
    # No further than it is allowed to go, and then it is said.
    box_.resolve(survey, 3, 1)
    ((what, cells),) = box_.unresolved(survey, 3, names)
    assert "the gap of 10 mm between" in what and cells == pytest.approx(0.01 / 0.02025)
    # A house beside it stays as coarse as it is.
    survey = mesh.Survey({"body0": parts["body0"]}, {"surroundings": parts["body1"]}, None)
    box_ = boxed([0, 0, 0], [0.4, 0.4, 0.4], ([0, 0, 0], [0.81, 0.4, 0.4]), mesh_size=0.05)
    box_.resolve(survey, 3, 4)
    assert box_.narrow[0] == "body0" and "surroundings" not in box_.levels
    # And a gap no narrower than the cells there are leaves everything as it is.
    wide = mesh.Survey({"body0": parts["body0"], "body1": parts["body1"] + [0.2, 0, 0]}, {}, None)
    box_ = boxed([0, 0, 0], [1.01, 0.4, 0.4], mesh_size=0.05)
    box_.resolve(wide, 3, 4)
    assert box_.narrow is None and set(box_.levels.values()) == {box_.level}


def test_a_member_inside_the_others_is_found_to_be():
    parts = {"body0": triangles((0, 0, 0), (100, 100, 100)), "body1": triangles((20, 20, 20), (80, 80, 80))}
    assert mesh.Survey(parts, {}, None).hidden == ["body1"]
    # Sharing a face, or poking out of one, it is not.
    parts["body1"] = triangles((20, 20, 100), (80, 80, 180))
    assert mesh.Survey(parts, {}, None).hidden == []


def test_a_force_is_settled_by_itself_and_not_by_what_the_stream_presses_with():
    # A slender body's: 3 N of drag where the stream presses with 10 N. It moves by a sixth of itself.
    mean, moved, swing = around.settled([[2.75, 0, 0]] * 2 + [[3.25, 0, 0]] * 2, 10.0)
    assert mean == pytest.approx([3, 0, 0]) and moved == pytest.approx(0.5 / 3) and swing == pytest.approx(0.25 / 3)
    # A steady swing has a mean that stands still, and is not a flow that does.
    _mean, moved, swing = around.settled([[2.0, 0, 0], [4.0, 0, 0]] * 4, 10.0)
    assert moved == pytest.approx(0.0) and swing == pytest.approx(1 / 3)
    # Next to no force is held against what the stream presses with, or every flow past a sheltered post would swing.
    _mean, moved, _swing = around.settled([[0.001, 0, 0]] * 2 + [[0.003, 0, 0]] * 2, 10.0)
    assert moved == pytest.approx(0.002 / 0.2)


def test_every_load_that_is_reported_is_held_to_standing_still_and_not_their_sum_alone():
    def by_whose(*args):
        return {(whose, which): (moved, swing) for whose, which, moved, swing in around.swings(*args)}

    looks = np.arange(20)
    # Two members that push each other apart, harder and harder: together they are pushed with 10 N, and stand still.
    apart = np.stack([5.0 + 0.2 * looks, 5.0 - 0.2 * looks], axis=1)[:, :, None] * [1.0, 0.0, 0.0]
    none = np.zeros((20, 2, 3))
    found = by_whose(apart, none, ["seat", "back"], 10.0, 1.0)
    assert found[None, "force"] == (0.0, 0.0) and found[None, "moment"] == (0.0, 0.0)
    assert found["seat", "force"][0] == pytest.approx(2.0 / 6.9) and found["back", "moment"] == (0.0, 0.0)
    # A push that wanders over the object is a moment that moves under a force that does not.
    even, wanders = np.full((20, 1, 3), [10.0, 0.0, 0.0]), (0.1 * looks)[:, None, None] * [0.0, 1.0, 0.0]
    found = by_whose(even, wanders, ["all"], 10.0, 1.0)
    # What there is one member of is said once.
    assert list(found) == [(None, "force"), (None, "moment")]
    assert found[None, "force"] == (0.0, 0.0) and found[None, "moment"][0] == pytest.approx(1.0 / 0.95)
    # Next to no moment is held against the stream's pressing at the end of an arm as long as the object, as is a force.
    found = by_whose(even, 1e-3 * wanders, ["all"], 10.0, 2.0)
    assert found[None, "moment"][0] == pytest.approx(1e-3 / (0.02 * 10.0 * 2.0))


def test_what_a_member_bears_is_held_against_no_less_than_a_tenth_of_the_whole():
    """A foot of a chair that swings by most of the 0.2 N it bears, under a seat that bears 95."""
    swing = 0.2 + 0.15 * (-1.0) ** np.arange(20)
    pushed = np.stack([np.full(20, 95.0), swing], axis=1)[:, :, None] * [1.0, 0.0, 0.0]
    found = around.swings(pushed, 0.3 * pushed, ["seat", "foot"], 70.0, 1.0)
    by = {(whose, which): off for whose, which, _moved, off in found}
    assert by["foot", "force"] == pytest.approx(0.15 / 9.52) and by["foot", "moment"] == pytest.approx(0.15 / 9.52)
    # One that bears more than that is held against itself, and the whole against itself alone.
    pushed[:, 1] *= 100
    by = {
        (whose, which): off for whose, which, _moved, off in around.swings(pushed, pushed, ["seat", "foot"], 70.0, 1.0)
    }
    assert by["foot", "force"] == pytest.approx(0.75) and by[None, "force"] == pytest.approx(15.0 / 115.0)


def judged(asked_, **found):
    """The findings of an answer that was not solved for."""
    answer = around.Answer.__new__(around.Answer)
    answer.box = asked_.box(asked_.request["mesh_size"])
    settings = {
        "still": False,
        "window": 500,
        "pushed": [0] * 20,
        "loads": [(None, "force", 0.0, 0.0), (None, "moment", 0.0, 0.0)],
        "residual": 1e-4,
        "time": "1000",
    }
    answer.wall = None
    answer.__dict__.update({**settings, **found})
    return [each["message"] for each in answer.untrusted(asked_)], answer


def test_what_cannot_be_relied_on_is_a_finding_no_validation_stands_in_for():
    case = around.Case(asked(box((0, 0, 0), (100, 100, 100)), ground="fixed"))
    assert judged(case)[0] == []
    for found, said in (
        (
            {"loads": [(None, "force", 0.06, 0.0)]},
            "The force did not settle: over the last 500 iterations its mean still moved ",
        ),
        ({"loads": [(None, "force", 0.06, 0.0)]}, "by 6.0 % of it"),
        ({"loads": [(None, "force", 0.0, 0.11)]}, "it swung by 11.0 % about that, with 10.0 % allowed. Raise"),
        ({"loads": [(None, "force", 0.0, 0.0), (None, "moment", 0.06, 0.0)]}, "The moment did not settle"),
        # The worse of the two first.
        (
            {"loads": [(None, "force", 0.06, 0.0), (None, "moment", 0.0, 0.3)]},
            "with 10.0 % allowed; nor did the force. Raise",
        ),
        ({"pushed": [0]}, "looked at 1 time"),
        ({"residual": 0.02}, "the pressure's residual was still 0.02"),
    ):
        ((message),) = judged(case, **found)[0]
        assert said in message, message
        # One that came to stand still has settled, however it got there.
        assert judged(case, **{**found, "still": True})[0] == []
    ((finding),) = around.Answer.untrusted(judged(case, loads=[(None, "force", 1.0, 0.0)])[1], case)
    assert finding["severity"] == "error" and "limit" not in finding


def test_what_a_member_bears_that_did_not_settle_is_warned_of_and_fails_nothing():
    case = around.Case(asked(box((0, 0, 0), (100, 100, 100)), ground="fixed"))
    calm = [(None, "force", 0.0, 0.0), (None, "moment", 0.01, 0.0)]
    messages, answer = judged(case, loads=calm + [("seat", "force", 0.14, 0.11), ("seat", "moment", 0.01, 0.3)])
    assert messages == []
    # Found beside the numbers by whoever reads those, and said to whoever reads the log: the worst first.
    found, (said,) = answer.restless(case)
    assert found == {"seat": {"moment": 0.3, "force": 0.14}}
    assert (
        "iterations the moment on 'seat' moved by 1.0 % and swung by 30.0 %; the force on 'seat' moved by 14.0 %"
        in said
    )
    assert "with 5.0 % and 10.0 % allowed" in said
    # Many are not all named, and all of them are there to be read.
    found, (said,) = judged(case, loads=calm + [("m%d" % k, "force", 0.2, 0.0) for k in range(7)])[1].restless(case)
    assert len(found) == 7 and "'m3'" in said and "'m4'" not in said and "; and 3 more, which 'bodies' has" in said
    # None of a flow that stood still, of one that nothing is known of, or of one whose members had settled.
    for calmer in ({"still": True}, {"pushed": [0]}, {"loads": calm + [("seat", "force", 0.04, 0.09)]}):
        loads = {"loads": calm + [("seat", "force", 0.14, 0.11)], **calmer}
        assert judged(case, **loads)[1].restless(case) == ({}, [])


def test_nothing_may_move_where_that_is_what_is_asked_for():
    """`settled: 0`: what did not move at all has settled, and whatever did has not."""
    case = around.Case(asked(box((0, 0, 0), (100, 100, 100)), ground="fixed", settled=0))
    messages, answer = judged(case)
    assert messages == [] and answer.restless(case) == ({}, [])
    whole = [(None, "force", 1e-6, 0.0), (None, "moment", 0.0, 0.03)]
    messages, answer = judged(case, loads=whole + [("leg", "force", 0.0, 1e-6), ("leg", "moment", 0.0, 0.0)])
    # The one that was off by more is first, as where something is allowed.
    ((message),) = messages
    assert message.startswith("The moment did not settle") and "nor did the force" in message
    assert answer.restless(case)[0] == {"leg": {"force": 1e-6}}


@pytest.mark.parametrize("key", ["settled", "settled_residual", "wall_share"])
@pytest.mark.parametrize("stated", ["fast", None, -0.05, math.nan])
def test_a_limit_that_is_none_is_refused_before_anything_is_solved(key, stated):
    with pytest.raises(support.ToolFailed, match="'%s' is .*: it is .*, such as 0" % key):
        around.Case(asked(box((0, 0, 0), (100, 100, 100)), **{key: stated}))


@pytest.mark.parametrize("stated, given", [({}, "1e-06"), ({"residual": 1e-7}, "1e-07"), ({"residual": 0.01}, "1e-05")])
def test_the_solver_says_that_a_flow_stands_still_by_no_loose_residual(tmp_path, stated, given):
    around._write_solver(str(tmp_path), stated, 10.0, 1.5e-5, ["object"], None, True)
    with open(tmp_path / "system" / "fvSolution") as f:
        assert 'residualControl { p %s; U %s; "(k|omega)" %s; }' % (given, given, given) in f.read()


def test_a_mesh_too_coarse_for_a_thin_object_or_for_a_wall_function_is_told():
    shape = box((0, 0, 0), (10, 1000, 1000))
    case = around.Case(asked(shape, ground="fixed", cells_across=3, thin_levels=2))
    ((message),) = judged(case)[0]
    assert "10 mm thick has 0.4 cells across it, and 3 are the fewest" in message
    assert judged(around.Case(asked(shape, ground="fixed", cells_across=3, thin_levels=5)))[0] == []

    class Faces:
        size = np.asarray([1.0, 1.0, 1.0, 1.0])

    case = around.Case(asked(box((0, 0, 0), (100, 100, 100)), ground="fixed"))
    fine = np.asarray([50.0, 100.0, 200.0, 250.0])
    assert judged(case, wall=fine, walls=Faces())[0] == []
    ((message),) = judged(case, wall=fine * 1.6, walls=Faces())[0] or ["none"]
    assert "50 % of the object are too thick for the wall function" in message
    # A longer body has a thicker boundary layer, and a wall function reaches further into it.
    longer = around.Case(asked(box((0, 0, 0), (10000, 100, 100)), speed=40.0, ground="fixed"))
    answer = judged(longer)[1]
    assert answer.reach(case) == 300.0 and 1000 < answer.reach(longer) < 3000


def test_how_fast_a_gas_is_beside_sound():
    shape = box((0, 0, 0), (100, 100, 100))
    assert around.Case(asked(shape, speed=102.0)).mach == pytest.approx(0.3, abs=0.001)
    water = asked(shape, speed=10.0)
    water["world"]["medium"] = {"material": "//:water", "density": 998.0, "viscosity": 1e-3}
    assert around.Case(water).mach is None
    # A wind that is slower near the ground is faster over the height it is stated at: at the top of a tower of 100 m
    # it is ln(100 / 0.03) / ln(10 / 0.03) times what it is at 10.
    tower = box((-1000, -1000, 0), (1000, 1000, 100000))
    windy = asked(tower, speed=80.0, ground="fixed")
    even = around.Case(windy)
    windy["world"]["medium"]["profile"] = {"height": 10000.0, "roughness": 30.0}
    case = around.Case(windy)
    assert even.mach == pytest.approx(80 / 340, abs=0.002) and even.mach < around.MACH
    assert case.mach == pytest.approx(even.mach * math.log(100 / 0.03) / math.log(10 / 0.03), rel=0.01)
    assert case.mach > around.MACH
    # And what tells a turbulent flow, and how far a wall function reaches, is the speed that is stated.
    assert case.fast == even.fast == 80.0
    # Under that height it is slower, and the stated speed is what counts.
    low = asked(box((0, 0, 0), (1000, 1000, 1000)), speed=80.0, ground="fixed")
    low["world"]["medium"]["profile"] = {"height": 10000.0, "roughness": 30.0}
    assert around.Case(low).mach == pytest.approx(even.mach)


def test_a_surface_is_written_as_one_named_solid(tmp_path):
    path = str(tmp_path / "s" / "x.stl")
    mesh.write_stl(path, "x", np.asarray([[[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 0, 0], [0, 0, 0], [0, 1, 0]]], float))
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


GRASS = {"height": 10000.0, "roughness": 50.0}


def test_a_wind_that_is_slower_near_the_ground_is_its_law_with_the_turbulence_of_it():
    wind = around.Wind(GRASS, 28.4, 2.0)
    assert wind.at(10.0) == pytest.approx(28.4) and wind.at(0.0) == 0.0
    assert wind.at(3.0) == pytest.approx(28.4 * math.log(61) / math.log(201))
    # u* = 0.41 V / ln((z + z0) / z0), and k = u*^2 / 0.3.
    assert wind.friction == pytest.approx(0.41 * 28.4 / math.log(201)) and wind.k == pytest.approx(16.07, abs=0.01)
    assert wind.omega(0.0) == pytest.approx(wind.friction / (0.41 * 0.3 * 0.05))
    # Sand grains whose size times its constant is E z0: the wall function is then ln(z / z0).
    assert "Ks uniform 0.98; Cs uniform 0.5" in wind.grains
    power = around.Wind({"height": 10000.0, "exponent": 0.2}, 20.0, 0.0)
    assert power.at(5.0) == pytest.approx(20.0 * 0.5**0.2) and power.at(-1.0) == 0.0
    # The roughness whose logarithm has the power's slope where its speed is stated: 1 / ln(z / z0) = 0.2.
    assert 1.0 / math.log(10.0 / power.rough) == pytest.approx(0.2)
    heights = wind.heights(30.0)
    assert heights[0] == 0.0 and heights[-1] == pytest.approx(30.0) and heights == sorted(heights)
    assert heights[1] < 0.01 and "origin 2;" in wind.inlet(30.0, lambda over: "%g" % wind.at(over))


def test_a_wind_is_no_slower_than_at_its_least_height():
    wind, bare = around.Wind({**GRASS, "minimum": 2000.0}, 28.4, 0.0), around.Wind(GRASS, 28.4, 0.0)
    assert wind.at(0.0) == wind.at(1.0) == wind.at(2.0) == pytest.approx(bare.at(2.0)) and wind.at(2.0) > 1.2 * bare.at(
        1.0
    )
    assert wind.at(5.0) == bare.at(5.0) and wind.omega(1.0) == bare.omega(2.0) and wind.k == bare.k
    # Over a floor that does not slow it down again.
    assert "nutkWallFunction" in wind.grains and "nutkRoughWallFunction" in bare.grains


def test_a_ground_rougher_than_its_cells_and_a_stream_too_slow_for_a_wind_are_said():
    cube = box((0, -500, 0), (1000, 500, 1000))
    request = asked(cube, ground="fixed", speed=28.4)
    request["world"]["medium"]["profile"] = {"height": 10000.0, "roughness": 300.0}
    ((message),) = judged(around.Case(request))[0]
    assert "roughness length, 300 mm, is no less than how high the lowest cells" in message
    request["world"]["medium"]["profile"]["roughness"] = 100.0
    assert judged(around.Case(request))[0] == []
    slow = asked(box((0, -5, 0), (10, 5, 10)), ground="fixed", speed=1.0)
    slow["world"]["medium"]["profile"] = dict(GRASS)
    with pytest.raises(support.ToolFailed, match="turbulent one"):
        around.Case(slow)


@pytest.fixture
def solve(tmp_path):
    try:
        foam.find_bashrc()
    except support.ToolMissing as e:
        missing("no OpenFOAM here: %s" % e)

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


def test_the_notes_write_their_numbers_as_the_legend_does(solve):
    """12350 N, and not 1.235e+04: 'cae_support.figures', in every one of them."""
    cube = box((0, -1000, 0), (2000, 1000, 2000))
    request = asked(cube, ground="fixed", speed=140.0, mesh_size=0.2, iterations_around=60)
    request["world"]["medium"]["profile"] = dict(GRASS)
    answer, _ = solve(request)
    assert answer["measurements"]["force"][0] > 1e4
    along = support.figures(answer["measurements"]["force"][0], 4)
    assert answer["notes"][0].startswith("%s N along the stream at 140 m/s" % along) and "e+" not in along
    assert not [note for note in answer["notes"] if "e+" in note]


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


def test_a_member_inside_the_others_bears_nothing_and_stops_nobody(solve):
    shell, core = box((-50, -50, -50), (50, 50, 50)), box((-20, -20, -20), (20, 20, 20))
    answer, _ = solve(asked(assembly(shell, core), bodies=["shell", "core"], iterations_around=60))
    found = answer["measurements"]
    assert found["bodies"]["core"] == {"force": [0.0, 0.0, 0.0], "moment": [0.0, 0.0, 0.0]}
    assert found["bodies"]["shell"]["force"] == pytest.approx(found["force"])
    assert any("out of the stream and pushed by none of it: core" in note for note in answer["notes"])


def test_how_much_of_the_answer_is_the_mesh_s_is_told_when_it_is_asked(solve):
    shape = box((-50, -50, -50), (50, 50, 50))
    answer, _ = solve(asked(shape, mesh_study=True, iterations_around=100))
    changed = answer["quality"]["mesh_sensitivity"]
    assert changed > 0
    strict, _ = solve(asked(shape, mesh_study=True, iterations_around=100, mesh_sensitivity=changed / 200))
    assert any("The answer depends on the mesh" in each["message"] for each in strict["findings"])
    assert all("limit" not in each for each in strict["findings"])


def test_a_solve_goes_on_until_every_load_of_it_stands_still(solve, monkeypatch):
    pair = assembly(box((-50, -50, -50), (0, 50, 50)), box((0, -50, -50), (50, 50, 50)))
    request = asked(pair, bodies=["front", "back"], iterations_around=80, settled_residual=1.0)
    looked = []

    def stands(*loads):
        def swings(pushed, turned, members, pressing, size):
            looked.append((pushed.shape, turned.shape, members, size))
            return [(whose, which, 0.0, swing) for whose, which, swing in loads]

        return swings

    monkeypatch.setattr(around, "swings", stands((None, "force", 0.0), ("back", "force", 0.0)))
    answer, _ = solve(request)
    # As soon as there are enough looks at it.
    first = answer["quality"]["iterations"]
    assert first < 80 and looked[0] == (
        (around.LOOKS, 2, 3),
        (around.LOOKS, 2, 3),
        ["front", "back"],
        pytest.approx(0.1),
    )
    monkeypatch.setattr(around, "swings", stands((None, "force", 0.0), ("back", "force", 0.2)))
    answer, _ = solve(request)
    assert answer["quality"]["iterations"] == 80
    assert not any("did not settle" in each["message"] for each in answer["findings"])
    assert ["the force on 'back' moved by 0.0 % and swung by 20.0 %" in each for each in answer["warnings"]] == [True]
    bodies = answer["measurements"]["bodies"]
    assert bodies["back"]["unsettled"] == {"force": 0.2} and "unsettled" not in bodies["front"]


def test_a_loose_residual_leaves_it_to_the_loads_to_stand_still(solve, monkeypatch):
    """With 0.5 asked for the solver took any flow to stand still at the first look, and nobody looked at its loads."""
    looked, before = [], around.swings
    monkeypatch.setattr(around, "swings", lambda pushed, *more: looked.append(len(pushed)) or before(pushed, *more))
    request = asked(box((-5, -5, -5), (5, 5, 5)), speed=0.1, residual=0.5, iterations_around=200)
    # Given no more than the bound, it does not get there first: its loads are looked at until they stand still.
    answer, _ = solve(request)
    assert set(looked) == {around.LOOKS} and answer["quality"]["force_swing"] < around.STILL
    assert answer["quality"]["iterations"] < 200 and answer["findings"] == []
    # Where the solver may say so, it does, and the flow is looked at once, as it stands.
    monkeypatch.setattr(around, "SOLVED", 1e-3)
    looked.clear()
    answer, _ = solve(request)
    assert looked == [1] and answer["quality"]["residual"] <= 1e-3 and answer["findings"] == []


def test_a_gap_is_really_meshed_as_finely_as_it_is_said_to_be(solve, monkeypatch):
    cells, before = [], around.Walls.__init__

    def kept(walls, case, bodies):
        before(walls, case, bodies)
        cells.append(walls.centres)

    monkeypatch.setattr(around.Walls, "__init__", kept)
    pair = assembly(box((0, 0, 0), (100, 100, 100)), box((0, 110, 0), (100, 210, 100)))
    for finer in (0, 2):
        solve(
            asked(
                pair, bodies=["one", "other"], mesh_size=0.05, iterations_around=10, cells_across=3, thin_levels=finer
            )
        )
    # The middle of the gap, 10 mm of it: how many cells there are to a square of it, one behind another.
    coarse, fine = (
        len(each[(abs(each - [0.05, 0.105, 0.05]) < [0.02, 0.005, 0.02]).all(axis=1)]) * size**2 / 0.04**2
        for each, size in zip(cells, (0.084 / 2**3, 0.084 / 2**5))
    )
    assert coarse < 3 <= fine, (coarse, fine)


def test_a_stream_with_no_turbulence_at_all_is_refused_and_not_said_to_grow(solve):
    with pytest.raises(support.ToolFailed, match="state a 'turbulence_intensity' over 0"):
        solve(asked(box((-50, -50, -50), (50, 50, 50)), turbulence_intensity=0))


def test_a_solver_ends_with_what_started_it(tmp_path):
    """A run that is stopped has its script killed, and leaves no solver running behind it."""
    import subprocess
    import sys
    import time

    if not sys.platform.startswith("linux"):
        pytest.skip("a kernel that ends a child with its parent is Linux's")
    script = (
        "import subprocess, sys, openfoam_common as foam\n"
        "child = subprocess.Popen(['sleep', '60'], preexec_fn=foam._die_with_us)\n"
        "print(child.pid, flush=True)\n"
        "child.wait()\n"
    )
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}
    parent = subprocess.Popen([sys.executable, "-c", script], stdout=subprocess.PIPE, text=True, env=env)
    child = int(parent.stdout.readline())
    parent.kill()
    parent.wait()
    for _ in range(100):
        try:
            with open("/proc/%d/stat" % child) as f:
                if f.read().rsplit(")", 1)[1].split()[0] == "Z":
                    return
        except FileNotFoundError:
            return
        time.sleep(0.1)
    raise AssertionError("it is still running")


def test_a_case_that_is_kept_has_a_directory_of_its_own(tmp_path, monkeypatch):
    monkeypatch.delenv("PARTCAD_OPENFOAM_CASE", raising=False)
    assert foam.kept_in("/a/case") == "/a/case"
    monkeypatch.setenv("PARTCAD_OPENFOAM_CASE", str(tmp_path / "kept"))
    first, second = foam.kept_in("/a/case"), foam.kept_in("/a/case")
    assert first != second and os.path.dirname(first) == os.path.dirname(second) == str(tmp_path / "kept")


def _empty(case, size, cells):
    """The mesh of a box with nothing in it, metres a side and cells along each."""
    os.makedirs(os.path.join(case, "system"))
    length, width, height = size
    corners = [(0, 0, 0), (length, 0, 0), (length, width, 0), (0, width, 0)]
    corners += [(x, y, height) for x, y, _z in corners]
    foam.write(
        case,
        "system/blockMeshDict",
        "dictionary",
        "vertices (%s);\nblocks (hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1));\n"
        "boundary (inlet { type patch; faces ((0 4 7 3)); } outlet { type patch; faces ((1 2 6 5)); }\n"
        "floor { type wall; faces ((0 3 2 1)); } sides { type patch; faces ((0 1 5 4) (3 7 6 2) (4 5 6 7)); });\n"
        % (" ".join(mesh.vector(each) for each in corners), *cells),
    )


def test_a_time_is_named_by_its_iteration_however_many_there_were(tmp_path, solve):
    """The millionth, which OpenFOAM by itself calls 1e+06: reached from the one before it, in a box of eight cells."""
    case = str(tmp_path / "late")
    _empty(case, (2.0, 2.0, 2.0), (2, 2, 2))
    # Over grass, so that there is something left to solve for: an even stream is its own answer.
    around._write_solver(case, {}, 28.4, 1.48e-5, ["none"], "fixed", True, around.Wind(GRASS, 28.4, 0.0), 2.0)
    foam.write(case, "system/fvSchemes", "dictionary", around.SCHEMES % "upwind")
    foam.run(case, "blockMesh")
    os.rename(os.path.join(case, "0"), os.path.join(case, "999999"))
    foam.write(case, "system/controlDict", "dictionary", around._control(1000000, 1))
    foam.run(case, "simpleFoam")
    assert foam.times(case) == ["999999", "1000000"]


def test_a_time_that_is_not_the_iteration_it_is_of_is_refused_and_not_passed_over(tmp_path):
    for each in ("0", "950", "1000", "system"):
        os.makedirs(tmp_path / each)
    assert foam.times(str(tmp_path)) == ["950", "1000"]
    os.makedirs(tmp_path / "1e+06")
    with pytest.raises(support.ToolFailed, match="wrote a time as '1e\\+06'"):
        foam.times(str(tmp_path))


@pytest.mark.parametrize("least", [0.0, 2000.0])
def test_a_wind_reaches_the_object_as_it_came_in(tmp_path, solve, least):
    """In a box with nothing in it, over grass: within 2 % of its law above the lowest cell.

    One that is held under 2 m has no law there that a ground keeps: within a tenth, and over it but for the lowest cell.
    """
    wind, case = around.Wind({**GRASS, "minimum": least}, 28.4, 0.0), str(tmp_path / "empty")
    length, width, height, cells = 48.0, 6.0, 18.0, (80, 2, 30)
    _empty(case, (length, width, height), cells)
    around._write_solver(case, {}, 28.4, 1.48e-5, ["none"], "fixed", True, wind, height)
    foam.write(case, "system/controlDict", "dictionary", around._control(600, 600))
    foam.write(case, "system/fvSchemes", "dictionary", around.SCHEMES % "linearUpwind grad(U)")
    foam.run(case, "blockMesh")
    foam.run(case, "simpleFoam")
    (last,) = [each for each in os.listdir(case) if each.isdigit() and each != "0"]
    with open(os.path.join(case, last, "U")) as f:
        text = f.read()
    start = text.index("(", text.index("internalField"))
    values = text[start + 1 : text.index("\n)\n", start)].replace("(", " ").replace(")", " ").split()
    speed = np.asarray(values, dtype=float).reshape(cells[2], cells[1], cells[0], 3)[:, 1, cells[0] // 3, 0]
    over = (np.arange(cells[2]) + 0.5) * height / cells[2]
    for z, found in list(zip(over, speed))[1:18]:
        if not least or z > 5.0:
            assert found == pytest.approx(wind.at(z), rel=0.02), (z, found)
        else:
            assert 1.0 <= found / wind.at(z) < 1.1, (z, found)
    if least:
        assert speed[0] == pytest.approx(wind.at(over[0]), rel=0.06)


def test_what_stands_low_in_a_wind_is_pushed_less(solve):
    """By about its pressure where the object is, which is what a screening takes it for."""
    cube = box((0, -500, 0), (1000, 500, 1000))
    request = asked(cube, ground="fixed", speed=28.4)
    level, _surface = solve(request)
    request["world"]["medium"]["profile"] = dict(GRASS)
    slower, _surface = solve(request)
    wind = around.Wind(GRASS, 28.4, 0.0)
    part = np.mean([(wind.at(z) / 28.4) ** 2 for z in np.linspace(0.0, 1.0, 101)])
    found = slower["measurements"]["force"][0] / level["measurements"]["force"][0]
    assert 0.6 * part < found < 1.7 * part, (found, part)
    assert "it goes at 16.3 m/s at the top of the object" in " ".join(slower["notes"])


# A 254 mm rotor pushing down with 3 N, over a post 40 mm across that stands in its middle.
SWEPT, THRUST = math.pi * 127.0**2, 3.0
HOVER = math.sqrt(THRUST / (2.0 * AIR["density"] * SWEPT * 1e-6))


def rotor(center=(0.0, 0.0, 0.0), normal=(0.0, 0.0, -1.0)):
    return {"instance": "one", "disk": THRUST, "area": SWEPT, "centroid": list(center), "normal": list(normal)}


def under_a_rotor(speed, on=None):
    request = asked(box((-20, -20, -60), (20, 20, -20)), speed=speed, mesh_size=0.5, cells_across=2)
    request["boundary"] = [{"instance": "nothing"}, on or rotor()]
    request["reference"]["length"] = 0.254
    return request


def test_a_rotor_in_a_hover_draws_through_itself_what_its_momentum_says(solve, monkeypatch):
    pushed = []
    drive = around.Walls.driven

    def looked_at(walls, case, time, disk, cells):
        pushed.append(foam.read_labels(os.path.join(case, "constant", "polyMesh", "cellLevel"))[cells])
        return drive(walls, case, time, disk, cells)

    monkeypatch.setattr(around.Walls, "driven", looked_at)
    request = under_a_rotor(0.0)
    answer, _surface = solve(request)
    # No cell of it is twice as big as it is to be: the push would be twice as deep there, and with twice the force.
    assert pushed[0].min() >= around.Case(request).box(0.5).swept[0]
    found = answer["measurements"]
    assert found["induced_speed"] == pytest.approx(HOVER, rel=0.02)
    assert found["ideal_power"] == pytest.approx(THRUST * HOVER, rel=0.02)
    assert found["disk_loading"] == pytest.approx(THRUST / (SWEPT * 1e-6))
    # What it leaves pushes down on what is under it, and by a part of the thrust; none of that is the thrust itself.
    assert -0.1 * THRUST < found["force"][2] < -0.02 * THRUST
    assert abs(found["force"][0]) < 0.01 * THRUST and abs(found["force"][1]) < 0.01 * THRUST
    assert "stands still" in answer["notes"][0] and "not in the force on the object" in answer["notes"][1]
    assert answer["findings"] == []


def test_what_stands_close_under_a_rotor_does_not_change_how_fast_the_rest_goes(solve):
    """It has the smallest cells there are, where the fluid is slowest: they are not most of what a rotor drives."""
    request = under_a_rotor(0.0)
    # A bar 5 mm thick, 6 mm under the rotor: its cells reach into what the rotor pushes.
    request.update(wrapped=box((-100, -12, -11), (100, 12, -6)), cells_across=3, thin_levels=3)
    answer, _surface = solve(request)
    assert answer["measurements"]["induced_speed"] == pytest.approx(HOVER, rel=0.02)


def test_a_rotor_going_forward_moves_more_air_and_less_fast(solve):
    speed = 2.0 * HOVER
    answer, _surface = solve(under_a_rotor(speed))
    # Glauert's: v sqrt(V^2 + v^2) = the hover's squared, for a stream across it.
    induced = HOVER * math.sqrt(math.sqrt(4.0 + 1.0) - 2.0)
    assert answer["measurements"]["induced_speed"] == pytest.approx(induced, rel=0.05)


def test_a_rotor_is_given_cells_of_its_own_and_room_for_its_own_size():
    case = around.Case(under_a_rotor(0.0))
    drawn = case.box(0.5)
    assert drawn.cell(drawn.swept[0]) <= 0.254 / mesh.DISK_CELLS
    # The box is the rotor's, and not the post's, which is a sixth of it.
    assert drawn.base == pytest.approx(mesh.WORLD_CELL * 0.254)
    # The fastest there is, where the stream stands still: twice what goes through the rotor, behind it.
    assert case.fast == pytest.approx(2.0 * HOVER) and case.pressing == pytest.approx(THRUST)


def test_a_rotor_past_the_body_gives_every_point_of_a_sweep_the_same_cells():
    """Two of them on the ends of an arm, which is as long whichever way the stream comes."""
    bases = set()
    for yaw in (0, 30, 45, 90):
        turn = math.radians(yaw)
        request = asked(box((-300, -20, -20), (300, 20, 0)), (math.cos(turn), math.sin(turn), 0.0))
        request["boundary"] = [rotor((-300.0, 0.0, 20.0)), rotor((300.0, 0.0, 20.0))]
        case = around.Case(request)
        bases.add(round(case.box(0.05).base, 9))
        # In the box of what is meshed they are where the stream has them.
        assert case.everything[1][0] >= 0.3 * math.cos(turn) + 0.127 - 1e-9
    assert bases == {round(mesh.WORLD_CELL * 0.854, 9)}


def test_a_rotor_whose_sweep_is_not_known_is_refused():
    nothing = {**rotor(), "area": 0.0}
    with pytest.raises(support.ToolFailed, match="could not be read off its port"):
        around.Case(under_a_rotor(0.0, on=nothing))


@pytest.mark.record
def test_what_is_worked_out_around_an_object_is_handed_over_as_values(tmp_path):
    """The surface and its pressure, a value a triangle, as PartCAD reads them back - and no case beside them."""
    import cae_result

    points = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    record = tmp_path / "record"
    corners, pressure = np.array([[0, 1, 2], [0, 2, 3]]), np.array([60.0, -25.0])
    cfd_openfoam._hand_over({"record": str(record)}, points, corners, pressure)
    loaded = cae_result.load((record / "result.glb").read_bytes())
    assert not loaded.problems and loaded.default == {"field": "pressure", "range": "auto"}
    assert {name: (each["unit"], each["location"]) for name, each in loaded.fields.items()} == {
        "pressure": ("Pa", "face")
    }
    assert sorted(cae_result.scalars(loaded, "pressure", 0)) == [-25.0, 60.0]
    assert not json.loads((record / "record.json").read_text()).get("kept")
    # With nowhere to put them it is refused, as the result of a flow through a part is.
    with pytest.raises(support.ToolFailed, match="no record to write its result into"):
        cfd_openfoam._hand_over({}, points, corners, pressure)
