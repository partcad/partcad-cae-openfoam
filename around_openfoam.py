#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""A flow around an object, by OpenFOAM: `cfd:` with `domain: around`.

The object stands in a box of the world, a stream comes in at one end and leaves
at the other, and what it does to the object on the way is a force and a moment.
PartCAD has put the object where it stands in its scene, and works out what
follows from the force (`partcad.cae_around`).

**The frame.** The box is lined up with the stream: its X is along it, its Z is
across it and upright, whatever way the stream goes in the scene. Everything is
turned into that frame, in metres, before OpenFOAM sees it, and what comes back is
turned out of it. A stream from another side is then the same case with the object
turned, rather than a box the stream crosses at a slant.

**The mesh.** `blockMesh` fills the box with cubes and `snappyHexMesh` cuts the
object out of it, from its surface as triangles: a body each, so that the force on
each is had. A mesh cut out this way takes what an assembly is - solids that
touch, that overlap by a thread, that leave gaps - where a boolean of the world and
the object, for a mesher of volumes, would not. Edges are kept sharp, since where
a bluff body lets the stream go is most of its drag.

**The solve.** `simpleFoam`, the averaged equations with k-omega SST and wall
functions, or laminar below a Reynolds number where there is no turbulence to
model. What a bluff body leaves behind it is not steady, and an averaged solve of it
seldom stops moving: so what is judged is the force, over the last of the
iterations, and its mean over them is what is answered.
"""

import math
import os
import re
import shutil

import openfoam_common as foam
from openfoam_common import support

# How far the box goes past the object, in its own size: ahead of it, behind it,
# to its sides and over it.
AHEAD = 5.0
BEHIND = 10.0
ASIDE = 5.0

# How big the cells of the open world are, in the object's size: as near as
# halving the ones at the object comes to it. A wake is a halving short of those.
WORLD_CELL = 0.4

# How much of the box the object may fill: past this the stream is squeezed
# between the two, and the answer is of a duct.
BLOCKAGE = 0.05

# Below this there is no turbulence worth a model, over the reference length.
LAMINAR_BELOW = 2000.0

# The last part of the iterations, whose forces are averaged and held against each other.
TAIL = 0.5
# The first part, solved with schemes that smear and do not overshoot: what a
# solve started at full accuracy makes of the stream hitting a corner can grow
# without end, and what it settles to does not depend on how it began.
WARM_UP = 0.2
# Past this many times the stream's pressure on the object's shadow, a force is
# no force: a flow that grew without end has numbers too.
ABSURD = 20.0
# How often one of those is written, to be read.
SAMPLE_EVERY = 10

C_MU = 0.09


def axes_of(direction, up):
    """The box's axes in the scene's frame: along the stream, across it and level, across it and upright."""
    import numpy as np

    along = np.asarray(direction, dtype=float)
    along = along / np.linalg.norm(along)
    across = np.cross(np.asarray(up, dtype=float), along)
    if np.linalg.norm(across) < 1e-9:
        raise support.ToolFailed("The stream goes straight along the world's up, which has no side to stand on")
    across = across / np.linalg.norm(across)
    return np.stack([along, across, np.cross(along, across)])


def up_of(world):
    """The opposite of the world's gravity, or Z where it has none."""
    import numpy as np

    gravity = np.asarray(world.get("gravity") or [0.0, 0.0, 0.0], dtype=float)
    size = float(np.linalg.norm(gravity))
    return -gravity / size if size > 0 else np.asarray([0.0, 0.0, 1.0])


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


class Box:
    """The part of the world that is solved in: its corners, its cells, and where the wake is refined."""

    def __init__(self, low, high, everything, floor, cell):
        size = float(max(high - low))
        self.size = size
        # Room for the object, and for whatever stands beside it.
        near, far = everything
        self.low = [
            min(low[0] - AHEAD * size, near[0] - size),
            min(low[1] - ASIDE * size, near[1] - size),
            low[2] - ASIDE * size if floor is None else floor,
        ]
        self.high = [
            max(high[0] + BEHIND * size, far[0] + size),
            max(high[1] + ASIDE * size, far[1] + size),
            max(high[2] + ASIDE * size, far[2] + size),
        ]
        self.levels = max(int(round(math.log2(WORLD_CELL * size / cell))), 1)
        self.base = cell * 2**self.levels
        self.cells = [max(int(round((b - a) / self.base)), 2) for a, b in zip(self.low, self.high)]
        span = [0.5 * size, 0.5 * size, 0.5 * size]
        self.wake = (
            [a - s for a, s in zip(low, span)],
            [high[0] + 3.0 * size, high[1] + span[1], high[2] + span[2]],
        )

    @property
    def section(self):
        return (self.high[1] - self.low[1]) * (self.high[2] - self.low[2])


def _vector(values):
    return "(%s)" % " ".join("%.9g" % float(value) for value in values)


def _write_mesh_dictionaries(case, box, surfaces):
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
    floor { type wall; faces ((0 3 2 1)); }
    sides { type patch; faces ((0 1 5 4) (3 7 6 2) (4 5 6 7)); }
);
""" % (" ".join(_vector(corner) for corner in corners), *box.cells),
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
    foam.write(
        case,
        "system/snappyHexMeshDict",
        "dictionary",
        """
castellatedMesh true;
snap true;
addLayers false;
geometry
{
%s
    wake { type searchableBox; min %s; max %s; }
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
    features ( %s );
    refinementSurfaces { %s }
    refinementRegions { wake { mode inside; levels ((1e15 %d)); } }
    locationInMesh %s;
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
    multiRegionFeatureSnap true;
}
addLayersControls
{
    relativeSizes true;
    layers {}
    expansionRatio 1.2;
    finalLayerThickness 0.5;
    minThickness 0.1;
    nGrow 0;
    featureAngle 60;
    nRelaxIter 3;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedianAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 50;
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
        % (
            "\n".join("    %s { type triSurfaceMesh; name %s; }" % (file, name) for name, file in surfaces.items()),
            _vector(box.wake[0]),
            _vector(box.wake[1]),
            " ".join(
                '{ file "%s.eMesh"; level %d; }' % (os.path.splitext(file)[0], box.levels) for file in surfaces.values()
            ),
            " ".join(
                "%s { level (%d %d); patchInfo { type wall; } }" % (name, box.levels, box.levels) for name in surfaces
            ),
            box.levels - 1,
            _vector(inside),
        ),
    )


def _control(end):
    """The `controlDict` of a solve that stops at iteration `end`, keeping the last part of its fields."""
    return """
application     simpleFoam;
startFrom       latestTime;
stopAt          endTime;
endTime         %d;
deltaT          1;
writeControl    timeStep;
writeInterval   %d;
purgeWrite      %d;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
runTimeModifiable false;
""" % (end, SAMPLE_EVERY, max(int(end * TAIL) // SAMPLE_EVERY, 2))


SCHEMES = """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss %s;
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }
"""


def _solve(case, iterations):
    """Run the solver, warmed up first, and return what it printed at last."""
    warm = SAMPLE_EVERY * max(int(iterations * WARM_UP) // SAMPLE_EVERY, 1)
    try:
        if warm < iterations:
            foam.write(case, "system/controlDict", "dictionary", _control(warm))
            foam.write(case, "system/fvSchemes", "dictionary", SCHEMES % "upwind")
            foam.run(case, "simpleFoam", log="log.warmUp")
        foam.write(case, "system/controlDict", "dictionary", _control(iterations))
        foam.write(case, "system/fvSchemes", "dictionary", SCHEMES % "linearUpwindV grad(U)")
        return foam.run(case, "simpleFoam")
    except support.ToolFailed as e:
        if "sigFpe" in str(e):
            # What a division by nothing says of a flow, and not of the program.
            raise support.ToolFailed(
                "The flow grew without end instead of settling: refine the mesh ('mesh_size'), or make the object "
                "simpler"
            ) from e
        raise


def _write_solver(case, request, speed, nu, walls, floor, turbulent):
    """The dictionaries and the fields of the averaged equations: a stream in, a pressure out, and walls between.

    No function object is asked for the forces: Debian's OpenFOAM, which this
    package's image has, stops on any ('error in IOstream "sha1"'). The fields of
    the last iterations are written instead, and `Walls` adds the forces up.
    """
    iterations = int(request.get("iterations_around", 1000))
    residual = float(request.get("residual", 1e-6))
    foam.write(
        case,
        "system/controlDict",
        "dictionary",
        _control(iterations),
    )
    foam.write(case, "system/fvSchemes", "dictionary", SCHEMES % "linearUpwindV grad(U)")
    foam.write(
        case,
        "system/fvSolution",
        "dictionary",
        """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    consistent yes;
    residualControl { p %g; U %g; "(k|omega)" %g; }
}
relaxationFactors { equations { U 0.8; k 0.6; omega 0.6; } }
""" % (residual, residual, residual),
    )
    foam.write(case, "constant/transportProperties", "dictionary", "transportModel Newtonian;\nnu %.10g;\n" % nu)
    foam.write(
        case,
        "constant/turbulenceProperties",
        "dictionary",
        (
            "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n"
            if turbulent
            else "simulationType laminar;\n"
        ),
    )

    stream = _vector([speed, 0, 0])
    intensity = float(request.get("turbulence_intensity", 0.01))
    k = 1.5 * (intensity * speed) ** 2
    # What the stream carries in: ten times the fluid's own viscosity, as a tunnel's does.
    omega = k / (10.0 * nu)

    def field(name, cls, dimensions, inside, patches):
        rows = "\n".join("    %s { %s }" % row for row in patches)
        foam.write(
            case,
            "0/%s" % name,
            cls,
            "dimensions [%s];\ninternalField uniform %s;\nboundaryField\n{\n%s\n}\n" % (dimensions, inside, rows),
        )

    names = '"(%s)"' % "|".join(walls)
    standing = "type slip;" if floor is None else None
    under = {
        "U": standing or ("type noSlip;" if floor == "fixed" else "type fixedValue; value uniform %s;" % stream),
        "p": standing or "type zeroGradient;",
        "k": standing or "type kqRWallFunction; value uniform %.9g;" % k,
        "omega": standing or "type omegaWallFunction; value uniform %.9g;" % omega,
        "nut": standing or "type nutkWallFunction; value uniform 0;",
    }
    slip = ("sides", "type slip;")
    field(
        "U",
        "volVectorField",
        "0 1 -1 0 0 0 0",
        stream,
        [
            ("inlet", "type fixedValue; value uniform %s;" % stream),
            ("outlet", "type inletOutlet; inletValue uniform (0 0 0); value uniform %s;" % stream),
            slip,
            ("floor", under["U"]),
            (names, "type noSlip;"),
        ],
    )
    field(
        "p",
        "volScalarField",
        "0 2 -2 0 0 0 0",
        "0",
        [
            ("inlet", "type zeroGradient;"),
            ("outlet", "type fixedValue; value uniform 0;"),
            slip,
            ("floor", under["p"]),
            (names, "type zeroGradient;"),
        ],
    )
    if not turbulent:
        return
    for name, dimensions, value, wall in (
        ("k", "0 2 -2 0 0 0 0", k, "type kqRWallFunction; value uniform %.9g;" % k),
        ("omega", "0 0 -1 0 0 0 0", omega, "type omegaWallFunction; value uniform %.9g;" % omega),
    ):
        field(
            name,
            "volScalarField",
            dimensions,
            "%.9g" % value,
            [
                ("inlet", "type fixedValue; value uniform %.9g;" % value),
                ("outlet", "type inletOutlet; inletValue uniform %.9g; value uniform %.9g;" % (value, value)),
                slip,
                ("floor", under[name]),
                (names, wall),
            ],
        )
    field(
        "nut",
        "volScalarField",
        "0 2 -1 0 0 0 0",
        "0",
        [
            ('"(inlet|outlet)"', "type calculated; value uniform 0;"),
            slip,
            ("floor", under["nut"]),
            (names, "type nutkWallFunction; value uniform 0;"),
        ],
    )


class Walls:
    """The object's own faces in the mesh: where each is, which way it looks, and the cell the stream is in before it."""

    def __init__(self, case, bodies):
        import numpy as np

        points = foam.read_numbers(os.path.join(case, "constant", "polyMesh", "points"), 3)
        sizes, corners = foam.read_faces_flat(case)
        owner = np.asarray(foam.read_owner(case), dtype=int)
        starts = np.concatenate([[0], np.cumsum(sizes)[:-1]])
        self.cells = int(owner.max()) + 1
        patches = foam.read_boundary(case)
        self.patches = {name: slice(start, start + count) for name, (_k, start, count) in patches.items()}
        self.missing = [name for name in bodies if name not in patches or patches[name][2] == 0]
        if self.missing:
            return

        # Every face's middle and its area as a vector, out of the cell that owns it: OpenFOAM's
        # own sums, over the triangles between a face's edges and the mean of its corners.
        face_of = np.repeat(np.arange(len(sizes)), sizes)
        after = np.arange(len(corners)) + 1
        last = starts + sizes - 1
        after[last] = starts
        here, there = points[corners], points[corners[after]]
        mean = np.stack([np.bincount(face_of, here[:, k], len(sizes)) for k in range(3)], 1) / sizes[:, None]
        pieces = 0.5 * np.cross(there - here, mean[face_of] - here)
        self.areas = np.stack([np.bincount(face_of, pieces[:, k], len(sizes)) for k in range(3)], 1)
        weights = np.linalg.norm(pieces, axis=1)
        middles = (here + there + mean[face_of]) / 3.0
        whole = np.maximum(np.bincount(face_of, weights, len(sizes)), 1e-300)
        self.middles = np.stack([np.bincount(face_of, weights * middles[:, k], len(sizes)) for k in range(3)], 1)
        self.middles /= whole[:, None]

        # And the middle of each cell on a wall, from the pyramids on its faces.
        neighbour = np.asarray(foam.read_labels(os.path.join(case, "constant", "polyMesh", "neighbour")), dtype=int)
        inner = len(neighbour)
        cell = np.concatenate([owner, neighbour])
        faces = np.concatenate([np.arange(len(owner)), np.arange(inner)])
        out = np.concatenate([np.ones(len(owner)), -np.ones(inner)])
        count = np.bincount(cell, minlength=self.cells)
        guess = np.stack([np.bincount(cell, self.middles[faces, k], self.cells) for k in range(3)], 1) / count[:, None]
        volumes = out * ((self.middles[faces] - guess[cell]) * self.areas[faces]).sum(axis=1) / 3.0
        tops = 0.75 * self.middles[faces] + 0.25 * guess[cell]
        total = np.maximum(np.bincount(cell, volumes, self.cells), 1e-300)
        self.centres = np.stack([np.bincount(cell, volumes * tops[:, k], self.cells) for k in range(3)], 1)
        self.centres /= total[:, None]

        self.bodies = list(bodies)
        chosen = [np.arange(len(sizes))[self.patches[name]] for name in bodies]
        self.whose = np.concatenate([np.full(len(each), index) for index, each in enumerate(chosen)])
        self.faces = np.concatenate(chosen)
        self.behind = owner[self.faces]
        area = self.areas[self.faces]
        self.size = np.linalg.norm(area, axis=1)
        # Out of the fluid and into the object, as a boundary's faces look.
        self.into = area / np.maximum(self.size, 1e-300)[:, None]
        self.at = self.middles[self.faces]
        self.away = np.maximum(((self.at - self.centres[self.behind]) * self.into).sum(axis=1), 1e-12)
        # As triangles, to be drawn.
        self.corners = [corners[starts[face] : starts[face] + sizes[face]] for face in self.faces]
        self.points = points

    def pressure(self, case, time):
        """The pressure on each face over the density: its cell's, as no pressure changes across a wall's layer."""
        return foam.read_field(case, time, "p", self.cells)[self.behind]

    def load(self, case, time, nu, turbulent):
        """What the fluid pushes each face with, over the density: (its pressure, the force on it)."""
        import numpy as np

        pressure = self.pressure(case, time)
        speed = foam.read_field(case, time, "U", self.cells)[self.behind]
        # The friction, as the solver has it: the speed along the wall in the cell before it, over how far that is.
        along = speed - (speed * self.into).sum(axis=1)[:, None] * self.into
        thick = np.full(len(self.faces), nu)
        if turbulent:
            for index, name in enumerate(self.bodies):
                mine = self.whose == index
                thick[mine] += np.asarray(foam.read_patch(case, time, "nut", name) or [0.0])
        friction = thick / self.away * self.size
        return pressure, (pressure * self.size)[:, None] * self.into + friction[:, None] * along

    def y_plus(self, case, time, nu):
        """How far the cells on the walls are from them, in the lengths a turbulent wall is measured in: the mean."""
        import numpy as np

        k = np.maximum(foam.read_field(case, time, "k", self.cells)[self.behind], 0.0)
        return float((C_MU**0.25 * np.sqrt(k) * self.away / nu * self.size).sum() / self.size.sum())

    def triangles(self):
        """Every face as triangles of its own points: (points, triangles, which face each is of)."""
        import numpy as np

        points, triangles, faces = [], [], []
        for index, corners in enumerate(self.corners):
            base = len(points)
            points.extend(self.points[corners])
            for k in range(1, len(corners) - 1):
                # Turned about: a boundary's faces look into the object, and a surface is looked at from outside.
                triangles.append((base, base + k + 1, base + k))
                faces.append(index)
        return np.asarray(points), np.asarray(triangles, dtype=int), np.asarray(faces, dtype=int)


def settled(history, scale):
    """The mean of a history, and how far its first half's mean is from its second's as a fraction of `scale`."""
    import numpy as np

    history = np.asarray(history)
    half = max(len(history) // 2, 1)
    moved = float(np.linalg.norm(history[:half].mean(axis=0) - history[-half:].mean(axis=0)))
    return history.mean(axis=0), moved / scale if scale > 0 else 0.0


def analyse(request, case, hand_over):
    """The scenario at one point, solved in `case`: the answer `cfd_openfoam.process` gives.

    `hand_over` takes the object's surface: its points in the scene's frame, in
    metres, its triangles, and the pressure on each, in Pa.
    """
    import flow_shape
    import numpy as np

    world, stream = request["world"], request["stream"]
    medium = world["medium"]
    density, viscosity = float(medium["density"]), medium.get("viscosity")
    if viscosity is None:
        raise support.ToolFailed("The medium '%s' states no 'viscosity'" % medium.get("material"))
    speed, nu = float(stream["speed"]), float(viscosity) / density
    up = up_of(world)
    turn = axes_of(stream["direction"], up)
    ground = request.get("ground")
    if ground and abs(float(turn[0] @ up)) > 1e-6:
        raise support.ToolFailed(
            "The stream goes into the ground, or out of it: state 'ground: none' for a stream with a 'pitch'"
        )

    names = request.get("bodies") or []
    bodies = {
        name: flow_shape.triangles_of(shape) @ turn.T * 1e-3
        for name, shape in members_of(request["wrapped"], names).items()
    }
    others = {}
    if request.get("surroundings") is not None:
        others["surroundings"] = flow_shape.triangles_of(request["surroundings"]) @ turn.T * 1e-3
    corners = np.concatenate([each.reshape(-1, 3) for each in bodies.values()])
    low, high = corners.min(axis=0), corners.max(axis=0)
    every = np.concatenate([each.reshape(-1, 3) for each in [*bodies.values(), *others.values()]])
    floor = float(world["ground"]["height"]) * 1e-3 if ground else None
    if floor is not None and low[2] < floor - 1e-4:
        raise support.ToolFailed("The object is %.3g m under the ground it stands on" % (floor - low[2]))
    cell = float(request.get("mesh_size", 0.05)) * float(max(high - low))
    box = Box(low, high, (every.min(axis=0), every.max(axis=0)), floor, cell)
    blockage = float(request["silhouette"]["area"]) * 1e-6 / box.section
    if blockage > BLOCKAGE:
        raise support.ToolFailed("The object fills %.1f %% of the stream it is solved in" % (100.0 * blockage))

    clear(case)
    surfaces = {}
    for name, triangles in {**bodies, **others}.items():
        surfaces[name] = "%s.stl" % name
        write_stl(os.path.join(case, "constant", "triSurface", surfaces[name]), name, triangles)
    reference = request["reference"]
    length = float(reference["length"])
    turbulent = speed * length / nu >= LAMINAR_BELOW
    point = turn @ (np.asarray(reference["point"], dtype=float) * 1e-3)
    _write_mesh_dictionaries(case, box, surfaces)
    _write_solver(case, request, speed, nu, [*bodies, *others], ground, turbulent)

    foam.run(case, "blockMesh")
    foam.run(case, "surfaceFeatureExtract")
    foam.run(case, "snappyHexMesh", "-overwrite")
    # snappyHexMesh leaves fields of its own beside ours, which the solver has no use for.
    for left in ("cellLevel", "pointLevel"):
        extra = os.path.join(case, "0", left)
        if os.path.exists(extra):
            os.remove(extra)
    walls = Walls(case, bodies)
    if walls.missing:
        raise support.ToolFailed(
            "The mesh has nothing of %s: make 'mesh_size' smaller than the thinnest of the object"
            % ", ".join(names[int(each[4:])] if names else "the object" for each in walls.missing)
        )
    log = _solve(case, int(request.get("iterations_around", 1000)))

    times = foam.times(case)
    iterations = int(times[-1])
    if "SIMPLE solution converged" in log:
        # It stands still: what it came to is the answer, and what it went through on the way is no part of it.
        times = times[-1:]
    times = [each for each in times if int(each) > iterations - max(int(iterations * TAIL), 1)]
    pushed, turned, pressures = [], [], []
    for each in times:
        pressure, force = walls.load(case, each, nu, turbulent)
        pressures.append(pressure * density)
        pushed.append([(force[walls.whose == index] * density).sum(axis=0) for index in range(len(bodies))])
        turning = np.cross(walls.at - point, force * density)
        turned.append([turning[walls.whose == index].sum(axis=0) for index in range(len(bodies))])
    pushed, turned = np.asarray(pushed), np.asarray(turned)
    pressing = 0.5 * density * speed**2 * float(request["silhouette"]["area"]) * 1e-6
    total, moved = settled(pushed.sum(axis=1), pressing)
    if not np.isfinite(total).all() or float(np.linalg.norm(total)) > ABSURD * pressing:
        raise support.ToolFailed(
            "The flow grew without end instead of settling: refine the mesh ('mesh_size'), or make the object simpler"
        )
    moment = turned.sum(axis=1).mean(axis=0)
    pressure = np.mean(pressures, axis=0)
    points, triangles, faces = walls.triangles()
    hand_over(points @ turn, triangles, pressure[faces])

    measured = {
        "force": [float(each) for each in turn.T @ total],
        "moment": [float(each) for each in turn.T @ moment],
        "peak_pressure": float(pressure.max()),
        "min_pressure": float(pressure.min()),
    }
    if names:
        measured["bodies"] = {
            name: {
                "force": [float(each) for each in turn.T @ pushed[:, index].mean(axis=0)],
                "moment": [float(each) for each in turn.T @ turned[:, index].mean(axis=0)],
            }
            for index, name in enumerate(names)
        }
    quality = {
        "cells": walls.cells,
        "iterations": iterations,
        "residual": _residual(log),
        "blockage": 100.0 * float(blockage),
        "force_drift": moved,
    }
    if turbulent:
        quality["y_plus"] = walls.y_plus(case, times[-1], nu)
    findings = []
    limit = float(request.get("settled", 0.05))
    if moved > limit:
        findings.append(
            {
                "severity": "warning",
                "message": (
                    "The force did not settle: over the last %d iterations it still moved by %.1f %% of the stream's "
                    "pressure on the object's shadow, past the %.1f %% allowed. Raise 'iterations_around', or refine "
                    "the mesh ('mesh_size')." % (max(int(iterations * TAIL), 1), 100.0 * moved, 100.0 * limit)
                ),
            }
        )
    return {
        "success": True,
        "findings": findings,
        "measurements": measured,
        "quality": quality,
        "notes": [
            "%.4g N along the stream at %.4g m/s, %s, over %d cells and %d iterations"
            % (total[0], speed, "k-omega SST" if turbulent else "laminar", walls.cells, iterations)
        ],
    }


def _residual(log):
    """The pressure's initial residual at the last iteration."""
    found = re.findall(r"Solving for p, Initial residual = ([-+\d.eE]+)", log)
    return float(found[-1]) if found else None


def clear(case):
    """Take away what an earlier run left in a case kept for debugging: a mesh is made at the last time there is."""
    for left in ["constant", "system"] + [each for each in os.listdir(case) if re.fullmatch(r"\d+(\.\d+)?", each)]:
        shutil.rmtree(os.path.join(case, left), ignore_errors=True)
