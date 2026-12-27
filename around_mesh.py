#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""The world around an object, as a mesh: how big it is, how fine, and where.

What is meshed is a box of the world with the object, and whatever else is in the
scene, cut out of it. `blockMesh` fills the box with cubes and `snappyHexMesh` halves
them as often as each surface asks for.

**How big.** The box goes five sizes past what stands in it, and ten behind, a
size being the largest dimension of everything in it. A house beside a chair makes
a box for a house.

**How fine.** The cubes of the open world are `WORLD_CELL` of that size, whatever
is asked for. At the object they are halved until they are no bigger than
`mesh_size` of the object's own largest dimension, so a finer setting halves them
once more and never makes the world coarser, and a stream from another side meets
the same cells. A member that is thin, and the narrowest gap there is - over the ground,
between two members, within one or to what stands beside the object - are given cells of
their own, `cells_across` of them, as far as `thin_levels` halvings go: what is still
too coarse then is told, and not hidden.
"""

import math
import os

import openfoam_common as foam
from openfoam_common import support

# How far the box goes past everything in it, in the size of that: ahead of it,
# behind it, to its sides and over it.
AHEAD = 5.0
BEHIND = 10.0
ASIDE = 5.0

# How big the cells of the open world are, in the size of everything in it.
WORLD_CELL = 0.4

# How many layers of ever thinner cells are laid on the object, and how much
# thinner each is than the next: what brings the first of them near enough for a
# wall function to be one.
LAYERS = 3
THINNER = 1.3
# The outermost of them, in the size of the cell it lies on.
OUTERMOST = 0.5

# How many cells there are across what a rotor sweeps, and how many of them deep the
# force it pushes with is.
DISK_CELLS = 24
DISK_LAYERS = 3
# How far behind a rotor its jet is meshed as finely as what it falls on, in its radius.
JET = 3.0

# Where a surface's thickness and its gaps are measured: at this many places of each member.
SAMPLES = 400
# A thickness is what this much of a member's surface is thinner than, and a gap what
# this much of the object's surface has less than before it: less is an edge or a seam.
THIN_SHARE = 0.10
GAP_SHARE = 0.02
# Two surfaces nearer than this touch, in metres.
CONTACT = 2e-4


def members_of(shape, names):
    """What an assembly's members are, in the order of `names`; the whole object where it has none."""
    if not names:
        return {"object": shape}
    from OCP.TopoDS import TopoDS_Iterator

    found, each = [], TopoDS_Iterator(shape)
    while each.More():
        found.append(each.Value())
        each.Next()
    if len(found) != len(names):
        raise support.ToolFailed("The assembly has %d members and its shape %d" % (len(names), len(found)))
    return {"body%d" % index: member for index, member in enumerate(found)}


def without_cavities(triangles):
    """A surface less every piece of it that closes round a hollow inside: no stream comes there.

    A square tube with a plate on either end is as thick as it is wide to what blows on
    it, and not as thick as its wall. A piece is what hangs together by its corners, and
    one that looks inwards is the wall of a hollow; a tube that is open is one piece, and
    all of it stays.
    """
    import numpy as np

    _places, corners = np.unique(np.round(triangles.reshape(-1, 3), 8), axis=0, return_inverse=True)
    corners = corners.reshape(-1, 3)
    piece = np.arange(len(_places))
    while True:
        lowest = piece[corners].min(axis=1)
        after = piece.copy()
        for each in corners.T:
            np.minimum.at(after, each, lowest)
        after = after[after]
        if (after == piece).all():
            break
        piece = after
    of = piece[corners[:, 0]]
    volumes = np.einsum("ij,ij->i", triangles[:, 0], np.cross(triangles[:, 1], triangles[:, 2]))
    inwards = np.bincount(of, weights=volumes, minlength=len(_places)) < 0
    kept = triangles[~inwards[of]]
    return kept if len(kept) else triangles


def write_stl(path, name, triangles):
    """Triangles as an ASCII STL of one solid, which is what names a patch for snappyHexMesh."""
    import numpy as np

    normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    sizes = np.linalg.norm(normals, axis=1)
    keep = sizes > 0
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("solid %s\n" % name)
        for normal, corners in zip(normals[keep] / sizes[keep][:, None], triangles[keep]):
            f.write("facet normal %.7g %.7g %.7g\nouter loop\n" % tuple(normal))
            for corner in corners:
                f.write("vertex %.9g %.9g %.9g\n" % tuple(corner))
            f.write("endloop\nendfacet\n")
        f.write("endsolid %s\n" % name)


# --------------------------------------------------------------------------- #
# What there is to resolve                                                    #
# --------------------------------------------------------------------------- #


def _hits(origins, directions, triangles):
    """How far each ray goes before each triangle, (rays, triangles): infinite for one it misses."""
    import numpy as np

    far = np.full((len(origins), len(triangles)), np.inf)
    a, one, two = triangles[:, 0], triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    for start in range(0, len(origins), 50):
        rays = slice(start, start + 50)
        o, d = origins[rays][:, None], directions[rays][:, None]
        across = np.cross(d, two[None])
        det = (one[None] * across).sum(axis=2)
        safe = np.where(np.abs(det) > 1e-30, det, np.inf)
        to = o - a[None]
        u = (to * across).sum(axis=2) / safe
        side = np.cross(to, one[None])
        v = (d * side).sum(axis=2) / safe
        t = (two[None] * side).sum(axis=2) / safe
        inside = np.isfinite(safe) & (u >= -1e-9) & (v >= -1e-9) & (u + v <= 1 + 1e-9)
        far[rays] = np.where(inside, t, np.inf)
    return far


def _spread(triangles, count):
    """`count` places over a surface, as evenly as its area lies, and which way each looks."""
    import numpy as np

    normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    areas = np.linalg.norm(normals, axis=1)
    chance = np.random.default_rng(1)
    steps = (np.arange(count) + chance.random(count)) / count
    which = np.minimum(np.searchsorted(np.cumsum(areas) / areas.sum(), steps), len(areas) - 1)
    r, s = chance.random(count), chance.random(count)
    r, s = np.where(r + s > 1, 1 - r, r), np.where(r + s > 1, 1 - s, s)
    chosen = triangles[which]
    places = chosen[:, 0] + r[:, None] * (chosen[:, 1] - chosen[:, 0]) + s[:, None] * (chosen[:, 2] - chosen[:, 0])
    return places, normals[which] / areas[which][:, None], float(areas.sum()) / 2.0


class Survey:
    """How thin each member is, which are inside others, and the narrowest gap the stream has to go through.

    `thick` is {member: metres}; `hidden` the members no part of whose surface is
    in the stream; `gap` is (metres, between what, whether that is the floor) or None.
    """

    def __init__(self, bodies, others, floor):
        import numpy as np

        self.thick, self.hidden, self.gap = {}, [], None
        everything = {**bodies, **others}
        gaps, weights, between = [], [], []
        for name, triangles in bodies.items():
            places, looks, area = _spread(triangles, SAMPLES)
            inwards = _hits(places, -looks, triangles)
            inwards[inwards < 1e-7] = np.inf
            through = np.sort(inwards.min(axis=1))
            through = through[np.isfinite(through)]
            if len(through):
                self.thick[name] = float(through[int(THIN_SHARE * (len(through) - 1))])

            # Out of its surface: what covers it, and what it faces across a gap.
            covered = np.zeros(len(places), dtype=bool)
            nearest = np.full(len(places), np.inf)
            facing = np.full(len(places), None, dtype=object)
            for other, solid in everything.items():
                low, high = solid.reshape(-1, 3).min(axis=0), solid.reshape(-1, 3).max(axis=0)
                out = _hits(places, looks, solid)
                out[out < 1e-7] = np.inf
                if other != name:
                    # Inside another, or against it: an odd number of its faces is ahead of a place just off this one.
                    near = ((places > low - CONTACT) & (places < high + CONTACT)).all(axis=1)
                    off = _hits(places + looks * CONTACT, looks, solid)
                    covered |= near & (np.isfinite(np.where(off > 0, off, np.inf)).sum(axis=1) % 2 == 1)
                first = out.min(axis=1)
                nearer = first < nearest
                nearest = np.where(nearer, first, nearest)
                facing[nearer] = other
            if floor is not None:
                down = np.where(looks[:, 2] < -1e-6, (places[:, 2] - floor) / np.maximum(-looks[:, 2], 1e-6), np.inf)
                covered |= down < CONTACT
                nearer = down < nearest
                nearest = np.where(nearer, down, nearest)
                facing[nearer] = "the ground"
            if covered.mean() > 0.995:
                self.hidden.append(name)
            open_ = ~covered & np.isfinite(nearest) & (nearest > CONTACT)
            gaps.append(nearest[open_])
            weights.append(np.full(int(open_.sum()), area / len(places)))
            between += [(name, other) for other in facing[open_]]
            self.area = getattr(self, "area", 0.0) + area
        gaps, weights = np.concatenate(gaps), np.concatenate(weights)
        order = np.argsort(gaps)
        enough = np.flatnonzero(np.cumsum(weights[order]) >= GAP_SHARE * self.area)
        if len(enough):
            at = order[enough[0]]
            self.gap = (float(gaps[at]), between[at], between[at][1] == "the ground")


# --------------------------------------------------------------------------- #
# The box, and its cells                                                      #
# --------------------------------------------------------------------------- #


def extent_of(points):
    """The largest dimension of a cloud of points along the axes it is given in."""
    points = points.reshape(-1, 3)
    return float((points.max(axis=0) - points.min(axis=0)).max())


class Box:
    """The part of the world that is solved in: its corners, its cells, and how often each surface halves them.

    `size` and `whole` are the largest dimension of the object and of everything in
    the flow, in the scene's own axes and not the stream's, so that every point of a
    sweep has the same cells. `low` and `high` are the object's corners along the
    stream, and `everything` those of all there is.
    """

    def __init__(self, low, high, everything, floor, size, whole, mesh_size):
        near, far = everything
        self.size = size
        self.base = WORLD_CELL * whole
        self.low = [
            near[0] - AHEAD * whole,
            near[1] - ASIDE * whole,
            near[2] - ASIDE * whole if floor is None else floor,
        ]
        reach = [far[0] + BEHIND * whole, far[1] + ASIDE * whole, far[2] + ASIDE * whole]
        self.cells = [max(int(math.ceil((b - a) / self.base - 1e-6)), 2) for a, b in zip(self.low, reach)]
        self.high = [a + count * self.base for a, count in zip(self.low, self.cells)]
        self.floor = floor
        self.level = self.halved_to(mesh_size * size)
        self.around = self.halved_to(mesh_size * whole)
        half = 0.5 * size
        self.wake = (
            [low[0] - half, low[1] - half, low[2] - half],
            [high[0] + 3.0 * size, high[1] + half, high[2] + half],
        )
        self.corners = (low, high)
        # Members with cells of their own, and the gap over the floor: (its height, the level of it).
        self.levels = {}
        self.under = None
        # Any other gap: (whose surface it is along, how wide it is, the level of it).
        self.narrow = None
        # The rotors, and the level of the cells each is in.
        self.disks, self.swept = [], []

    def halved_to(self, cell):
        """How often the world's cells are halved to be no bigger than `cell`."""
        return max(int(math.ceil(math.log2(self.base / cell) - 1e-9)), 1)

    def cell(self, level):
        return self.base / 2**level

    @property
    def section(self):
        return (self.high[1] - self.low[1]) * (self.high[2] - self.low[2])

    def resolve(self, survey, across, finer):
        """Give what is thin, and what is narrow, `across` cells, over at most `finer` halvings more than the rest."""
        for name, thick in survey.thick.items():
            self.levels[name] = min(max(self.level, self.halved_to(thick / across)), self.level + finer)
        if survey.gap is not None:
            wide, (one, _other), floor = survey.gap
            level = min(self.halved_to(wide / across), self.level + finer)
            if floor:
                if level >= self.level:
                    self.under = (wide, level)
            elif level > self.levels.get(one, self.level):
                # As far out from the member as what faces it. That one's surface is met by the same cells there, and
                # keeps its own everywhere else: it may be a house.
                self.levels[one] = level
                self.narrow = (one, wide, level)

    def sweep(self, disks):
        """Give each rotor cells small enough to push evenly over what it sweeps."""
        self.disks = list(disks)
        self.swept = [max(self.level, self.halved_to(2.0 * disk.radius / DISK_CELLS)) for disk in disks]

    def unresolved(self, survey, across, names):
        """What still has fewer than `across` cells across it: [(what it is, how many it has)]."""
        found = []
        for name, thick in survey.thick.items():
            cells = thick / self.cell(self.levels.get(name, self.level))
            if name not in survey.hidden and cells < across * (1 - 1e-9):
                found.append(("%s, %s mm thick" % (names.get(name, "the object"), support.figures(thick * 1e3)), cells))
        if survey.gap is not None:
            wide, (one, other), floor = survey.gap
            apart = support.figures(wide * 1e3)
            level = self.levels.get(one, self.level)
            if floor and self.under is not None:
                level = max(level, self.under[1])
            cells = wide / self.cell(level)
            if cells < across * (1 - 1e-9):
                other = names.get(other, other)
                if other == names.get(one, "the object"):
                    said = "the gap of %s mm in %s" % (apart, other)
                else:
                    said = "the gap of %s mm between %s and %s" % (apart, names.get(one, "the object"), other)
                found.append((said, cells))
        return sorted(found, key=lambda each: each[1])


def shadow_of(triangles):
    """The area of what a surface shades along X, in the units of its points squared."""
    import flow_shape

    return flow_shape.silhouette(triangles * 1e3, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0])["area"] * 1e-6


def vector(values):
    return "(%s)" % " ".join("%.9g" % float(value) for value in values)


def write_dictionaries(case, box, surfaces):
    """`blockMeshDict`, `surfaceFeatureExtractDict` and `snappyHexMeshDict`, for the surfaces {name: file}."""
    (x0, y0, z0), (x1, y1, z1) = box.low, box.high
    corners = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0), (x0, y0, z1), (x1, y0, z1), (x1, y1, z1)]
    corners.append((x0, y1, z1))
    foam.write(
        case,
        "system/blockMeshDict",
        "dictionary",
        """
convertToMeters 1;
vertices ( %s );
blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    floor { type %s; faces ((0 3 2 1)); }
    sides { type patch; faces ((0 1 5 4) (3 7 6 2) (4 5 6 7)); }
);
"""
        # A floor nothing sticks to is no wall: a model of turbulence measures how far it is from those.
        % (" ".join(vector(corner) for corner in corners), *box.cells, "patch" if box.floor is None else "wall"),
    )
    foam.write(
        case,
        "system/surfaceFeatureExtractDict",
        "dictionary",
        "\n"
        + "\n".join(
            "%s { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } "
            "subsetFeatures { nonManifoldEdges yes; openEdges yes; } writeObj no; }" % file
            for file in surfaces.values()
        )
        + "\n",
    )
    # Upstream of everything, and on no face of the box's own cells.
    inside = [
        a + (0.5 + 0.0137 * (k + 1)) * (b - a) / count
        for k, (a, b, count) in enumerate(zip(box.low, box.high, box.cells))
    ]

    def level(name):
        return box.levels.get(name, box.around if name == "surroundings" else box.level)

    shapes = ["wake { type searchableBox; min %s; max %s; }" % (vector(box.wake[0]), vector(box.wake[1]))]
    regions = ["wake { mode inside; levels ((1e15 %d)); }" % max(box.level - 1, 0)]
    if box.under is not None:
        low, high = box.corners
        height, finer = box.under
        margin = 2.0 * box.cell(finer)
        shapes.append(
            "under { type searchableBox; min %s; max %s; }"
            % (
                vector([low[0] - margin, low[1] - margin, box.floor - margin]),
                vector([high[0] + margin, high[1] + margin, box.floor + height]),
            )
        )
        regions.append("under { mode inside; levels ((1e15 %d)); }" % finer)
    if box.narrow is not None:
        name, wide, finer = box.narrow
        regions.append("%s { mode distance; levels ((%.9g %d)); }" % (name, wide, finer))
    for index, (disk, finer) in enumerate(zip(box.disks, box.swept)):
        # Round the force itself, and the jet behind it once coarser.
        # A cell is halved where its middle is in here, and one twice as big whose middle is not may still reach into
        # what pushes, by half its diagonal: left whole, it would push twice as deep there, and with twice the force.
        reach = math.sqrt(3.0) * box.cell(finer)
        deep = 0.5 * DISK_LAYERS * box.cell(finer) + reach
        for name, ahead, behind, wide, fine in (
            ("rotor%d" % index, deep, deep, disk.radius + reach, finer),
            ("jet%d" % index, 0.5 * disk.radius, JET * disk.radius, disk.radius * 1.2, max(finer - 1, box.level - 1)),
        ):
            shapes.append(
                "%s { type searchableCylinder; point1 %s; point2 %s; radius %.9g; }"
                % (name, vector(disk.center - ahead * disk.axis), vector(disk.center + behind * disk.axis), wide)
            )
            regions.append("%s { mode inside; levels ((1e15 %d)); }" % (name, fine))
    foam.write(
        case,
        "system/snappyHexMeshDict",
        "dictionary",
        SNAPPY
        % {
            "surfaces": "\n".join(
                "    %s { type triSurfaceMesh; name %s; }" % (file, name) for name, file in surfaces.items()
            ),
            "shapes": "\n    ".join(shapes),
            "edges": " ".join(
                '{ file "%s.eMesh"; level %d; }' % (os.path.splitext(file)[0], level(name))
                for name, file in surfaces.items()
            ),
            "levels": " ".join(
                "%s { level (%d %d); patchInfo { type wall; } }" % (name, level(name), level(name)) for name in surfaces
            ),
            "regions": " ".join(regions),
            "inside": vector(inside),
            "layered": '"(%s)" { nSurfaceLayers %d; }' % ("|".join(surfaces), LAYERS),
            "thinner": THINNER,
            "outermost": OUTERMOST,
        },
    )


SNAPPY = """
castellatedMesh true;
snap true;
addLayers true;
geometry
{
%(surfaces)s
    %(shapes)s
}
castellatedMeshControls
{
    maxLocalCells 20000000;
    maxGlobalCells 20000000;
    minRefinementCells 0;
    nCellsBetweenLevels 3;
    maxLoadUnbalance 0.1;
    resolveFeatureAngle 30;
    allowFreeStandingZoneFaces false;
    features ( %(edges)s );
    refinementSurfaces { %(levels)s }
    refinementRegions { %(regions)s }
    locationInMesh %(inside)s;
}
snapControls
{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 50;
    nRelaxIter 5;
    nFeatureSnapIter 10;
    implicitFeatureSnap false;
    explicitFeatureSnap true;
    // Where two members meet is an edge of neither's own surface: this finds it, as a place on both.
    multiRegionFeatureSnap true;
}
addLayersControls
{
    relativeSizes true;
    layers { %(layered)s }
    expansionRatio %(thinner)g;
    finalLayerThickness %(outermost)g;
    minThickness 0.05;
    nGrow 0;
    featureAngle 130;
    slipFeatureAngle 30;
    nRelaxIter 5;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedianAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 50;
    nRelaxedIter 20;
}
meshQualityControls
{
    maxNonOrtho 65;
    maxBoundarySkewness 20;
    maxInternalSkewness 4;
    maxConcave 80;
    minVol 1e-30;
    minTetQuality 1e-15;
    minArea -1;
    minTwist 0.02;
    minDeterminant 0.001;
    minFaceWeight 0.05;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
    relaxed { maxNonOrtho 75; }
}
mergeTolerance 1e-6;
"""
