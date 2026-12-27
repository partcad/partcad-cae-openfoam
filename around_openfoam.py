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

**The mesh** (`around_mesh`). `blockMesh` fills the box with cubes and `snappyHexMesh`
cuts the object out of it, from its surface as triangles: a body each, so that the
force on each is had. A mesh cut out this way takes what an assembly is - solids
that touch, that overlap by a thread, that leave gaps - where a boolean of the world
and the object, for a mesher of volumes, would not. Edges are kept sharp, since
where a bluff body lets the stream go is most of its drag.

**The solve.** `simpleFoam`, the averaged equations with k-omega SST and wall
functions, or laminar below a Reynolds number where there is no turbulence to
model. What a bluff body leaves behind it is not steady, and an averaged solve of it
seldom stops moving: so what is judged is the force, over the last of the
iterations, and its mean over them is what is answered.

**A wind that is slower near the ground** (the medium's `profile`) comes in by its
law, with the turbulence that goes with it, over a floor as rough as the law's: see
`Wind`.

**A rotor** (`disk:`) is a force on the fluid, spread evenly over the cells in the
circle its port draws, along its axis: see `Disk`. Where the stream stands still -
a hover - the box is open all round, and the rotors draw in what they push.

**What says it cannot be trusted** is a finding with no `limit`, which fails a
scenario whatever its `validation:` says: a force that had not settled, a mesh with
too few cells across what is thin or narrow, cells at the wall further out than a
wall function reaches, a fluid too fast to be incompressible, and an answer that
another mesh does not give.
"""

import math
import os
import re
import shutil

import around_mesh as mesh
import openfoam_common as foam
from openfoam_common import support

# How much of the box everything in it may fill: past this the stream is squeezed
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
# How many times the force is looked at over all of the iterations, and how few of them say nothing.
SAMPLES = 40
FEWEST = 5
# A flow every load of which stayed within this much of its mean over this many looks stands still, and is not solved
# for any longer.
STILL, LOOKS = 0.005, 8
# The solver itself takes a flow to stand still once its residuals are under what is asked for, and then no load is looked
# at over time. So it is given no looser a one than loads were seen to stand still at, and past that it is left to the
# loads. That is of one case: air at 10 m/s along a plate of 400 x 20 x 200 mm on the ground, on cells of 20 mm at the most,
# whose force and moment were within 0.01 % of where they ended at a residual of 1.3e-5.
SOLVED = 1e-5
# How far one of them may be from their mean, in what their mean may still have moved.
SWING = 2.0
# How many loads of members that had not settled a warning names.
NAMED = 4
# A force smaller than this much of the stream's pressure on the shadow is none, and is not what one is held against.
NO_FORCE = 0.02
# And what one member bears is held against no less than this much of what the whole object does: a foot of a chair may
# swing by a tenth of next to nothing, and no number that is read is any the worse for it.
OF_THE_WHOLE = 0.10

# Faster than this much of the speed of sound, a gas is no longer incompressible.
MACH = 0.3
# Which is known of a gas from how dense it is under the air's own pressure: of one with two atoms, near enough.
GAS_BELOW = 20.0
RATIO_OF_HEATS, ATMOSPHERE = 1.4, 101325.0

# Where a wall function is one: this many of the lengths a turbulent wall is
# measured in, and not past a fifth of the way through the boundary layer.
Y_PLUS = (30.0, 300.0)
IN_LAYER = 0.2

# How much of each new speed is taken where the stream stands still.
HOVER_RELAXED = 0.5

C_MU = 0.09
# The constants of the law of the wall, as OpenFOAM's wall functions have them.
KAPPA, E = 0.41, 9.8
# How many heights a profile is written at, from the ground to the top of the box.
HEIGHTS = 120


class Wind:
    """A wind that is slower near the ground, as a flow at rest with the ground under it has it.

    By the law of its `profile`: logarithmic, over ground of a roughness length, or a
    power of the height. The turbulence is what such a wind carries where nothing but
    the ground makes any (Richards and Hoxey, 1993): `k` the same at every height,
    u*^2 / sqrt(C_mu), and `omega` u* / (kappa sqrt(C_mu) (z + z0)).

    And the floor is as rough as that, or the wind would change its shape on the way
    to the object: OpenFOAM's wall function for sand grains is the law ln(z / z0)
    itself where their size times its constant is E z0. A
    power law says no roughness, and is given the one whose logarithm has its slope
    where its speed is stated: z0 = height exp(-1 / exponent).

    Under its `minimum` height it is no slower than there, which is a code's wind for
    what is low and none that a ground makes. So the floor under it is a smooth one: on a
    rough one the wind had lost half of its speed at the ground by the time it was at
    the object, and on this it is there within a tenth, and over it rather than under.
    """

    def __init__(self, profile, speed, floor):
        self.speed, self.floor = speed, floor
        self.height = float(profile["height"]) * 1e-3
        self.least = float(profile.get("minimum") or 0.0) * 1e-3
        self.exponent = float(profile["exponent"]) if "exponent" in profile else None
        self.rough = (
            float(profile["roughness"]) * 1e-3
            if self.exponent is None
            else self.height * math.exp(-1.0 / self.exponent)
        )
        self.friction = KAPPA * speed / math.log((self.height + self.rough) / self.rough)
        self.k = self.friction**2 / math.sqrt(C_MU)

    def at(self, over):
        """How fast it goes `over` metres over the ground."""
        over = max(over, self.least, 0.0)
        if self.exponent is not None:
            return self.speed * (over / self.height) ** self.exponent
        return self.friction / KAPPA * math.log((over + self.rough) / self.rough)

    def omega(self, over):
        return self.friction / (KAPPA * math.sqrt(C_MU) * (max(over, self.least, 0.0) + self.rough))

    def heights(self, top):
        """Heights over the ground to write it at, the closer the nearer to it."""
        reach = math.log((top + self.rough) / self.rough)
        return [self.rough * (math.exp(reach * index / (HEIGHTS - 1)) - 1.0) for index in range(HEIGHTS)]

    def inlet(self, top, value):
        """The inlet's condition: `value` of the height over the ground, up to `top` metres over it."""
        rows = " ".join("(%.9g %s)" % (over, value(over)) for over in self.heights(top))
        return "type fixedProfile; profile table (%s); direction (0 0 1); origin %.9g;" % (rows, self.floor)

    @property
    def grains(self):
        """The floor's own condition for the eddies' viscosity."""
        if self.least > 0:
            return "type nutkWallFunction; value uniform 0;"
        return "type nutkRoughWallFunction; Ks uniform %.9g; Cs uniform 0.5; value uniform 0;" % (2.0 * E * self.rough)


class Disk:
    """A rotor in the stream, without its blades: a circle that pushes the fluid through itself, in the box's axes.

    The thrust is on the fluid, and what it makes of the stream is solved for. The
    thrust on the object is none of what is measured: the force that comes back is
    what the fluid does to the object's surface, a downwash on what is under a rotor
    among it.
    """

    def __init__(self, record, turn, density):
        import numpy as np

        self.name = record.get("instance") or record.get("interface_label") or record.get("port") or "?"
        self.thrust, area = float(record["disk"]), float(record.get("area") or 0.0) * 1e-6
        if area <= 0.0:
            raise support.ToolFailed("What the rotor on '%s' sweeps could not be read off its port" % self.name)
        self.radius = math.sqrt(area / math.pi)
        self.center = turn @ (np.asarray(record["centroid"], dtype=float) * 1e-3)
        self.axis = turn @ np.asarray(record["normal"], dtype=float)
        # How fast the fluid goes through it in a hover, by its momentum: what there is to be fast where nothing else is.
        self.induced = math.sqrt(self.thrust / (2.0 * density * area))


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


def _control(end, every):
    """The `controlDict` of a solve that goes on to iteration `end`, writing its fields each `every` of them."""
    return """
application     simpleFoam;
startFrom       latestTime;
stopAt          endTime;
endTime         %d;
deltaT          1;
writeControl    timeStep;
writeInterval   %d;
purgeWrite      0;
writeFormat     ascii;
writePrecision  9;
writeCompression off;
%srunTimeModifiable false;
""" % (end, every, foam.TIMES)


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
    """Run the solver, stopping at each iteration whose force is looked at: yields (time, its residual, settled).

    For as long as it is asked for another. The fields of one of them are taken away
    once the next is there: a fine mesh's are hundreds of megabytes each.
    """
    warm = max(int(iterations * WARM_UP), 1)
    every = max(iterations // SAMPLES, 1)
    stops = [warm] if warm < iterations else []
    looked_at = list(range(iterations, warm if stops else 0, -every))
    before = None
    try:
        for end in sorted({*stops, *looked_at}):
            foam.write(case, "system/controlDict", "dictionary", _control(end, end))
            warming = end <= warm and warm < iterations
            foam.write(
                case, "system/fvSchemes", "dictionary", SCHEMES % ("upwind" if warming else "linearUpwindV grad(U)")
            )
            log = foam.run(case, "simpleFoam", log="log.warmUp" if warming else "log.simpleFoam")
            time = foam.times(case)[-1]
            settled = "SIMPLE solution converged" in log and not warming
            if before not in (None, time):
                shutil.rmtree(os.path.join(case, before), ignore_errors=True)
            before = time
            if settled or end in looked_at:
                yield time, _residual(log), settled
            if settled:
                return
    except support.ToolFailed as e:
        if "sigFpe" in str(e):
            # What a division by nothing says of a flow, and not of the program.
            raise support.ToolFailed(GREW) from e
        raise


GREW = "The flow grew without end instead of settling: refine the mesh ('mesh_size'), or make the object simpler"


def _write_disks(case, disks, box, density):
    """The rotors as a force on the cells each is in, once there are cells: which of them those are."""
    chosen, pushed = [], []
    for index, disk in enumerate(disks):
        # As thick as `DISK_LAYERS` of its cells: a force on one layer of them is a jump the pressure rings behind.
        half = 0.5 * mesh.DISK_LAYERS * box.cell(box.swept[index]) * disk.axis
        chosen.append(
            "{ name disk%d; type cellSet; action new; source cylinderToCell; p1 %s; p2 %s; radius %.9g; }"
            % (index, mesh.vector(disk.center - half), mesh.vector(disk.center + half), disk.radius)
        )
        pushed.append(
            "disk%d { type vectorSemiImplicitSource; active yes; selectionMode cellSet; cellSet disk%d; "
            "volumeMode absolute; injectionRateSuSp { U (%s 0); } }"
            % (index, index, mesh.vector(disk.thrust / density * disk.axis))
        )
    foam.write(case, "system/topoSetDict", "dictionary", "actions ( %s );\n" % " ".join(chosen))
    foam.run(case, "topoSet")
    cells = []
    for index, disk in enumerate(disks):
        cells.append(foam.read_labels(os.path.join(case, "constant", "polyMesh", "sets", "disk%d" % index)))
        if not len(cells[-1]):
            raise support.ToolFailed(
                "The rotor on '%s' is in no fluid: what its port draws is inside the object" % disk.name
            )
    foam.write(case, "constant/fvOptions", "dictionary", "\n".join(pushed) + "\n")
    return cells


def _write_solver(case, request, speed, nu, walls, floor, turbulent, wind=None, top=None, fast=None):
    """The dictionaries and the fields of the averaged equations: a stream in, a pressure out, and walls between.

    No function object is asked for the forces: Debian's OpenFOAM, which this
    package's image has, stops on any ('error in IOstream "sha1"'). The fields of
    the last iterations are written instead, and `Walls` adds the forces up.

    `wind` is one that is slower near the ground ('Wind'), and `top` how far over it
    the box goes. `fast` is how fast the fluid goes where the stream stands still and
    the rotors alone move it: the box is then open to all sides.
    """
    residual = min(float(request.get("residual", 1e-6)), SOLVED)
    foam.write(case, "system/controlDict", "dictionary", _control(1, 1))
    foam.write(case, "system/fvSchemes", "dictionary", SCHEMES % "upwind")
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
relaxationFactors { equations { U %g; k 0.6; omega 0.6; } }
"""
        # Fluid that only a rotor moves has nothing of its own to carry it over a jump.
        % (residual, residual, residual, 0.8 if fast is None else HOVER_RELAXED),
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

    stream = mesh.vector([speed, 0, 0])
    intensity = float(request.get("turbulence_intensity", 0.01))
    if turbulent and wind is None and not intensity > 0:
        raise support.ToolFailed(
            "A stream with no turbulence at all in it has none to model: state a 'turbulence_intensity' over 0, which "
            "for a stream as still as a good wind tunnel's is 0.001"
        )
    k = 1.5 * (intensity * (fast or speed)) ** 2
    # What the stream carries in: ten times the fluid's own viscosity, as a tunnel's does.
    omega = k / (10.0 * nu)
    incoming = {"U": "type fixedValue; value uniform %s;" % stream}
    incoming.update(
        {"k": "type fixedValue; value uniform %.9g;" % k, "omega": "type fixedValue; value uniform %.9g;" % omega}
    )
    if wind is not None:
        # Begun with everywhere: the wind and its turbulence as they are half way up what stands in it.
        middle = top / 4.0
        stream, k, omega = mesh.vector([wind.at(middle), 0, 0]), wind.k, wind.omega(middle)
        incoming = {
            "U": wind.inlet(top, lambda over: mesh.vector([wind.at(over), 0, 0])),
            "k": "type fixedValue; value uniform %.9g;" % wind.k,
            "omega": wind.inlet(top, lambda over: "%.9g" % wind.omega(over)),
        }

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
        "nut": standing or (wind.grains if wind is not None else "type nutkWallFunction; value uniform 0;"),
    }
    slip = ("sides", "type slip;")

    def ends(inlet, outlet, open_):
        """What the box's sides say of a field: a stream goes from one end to the other, and what stands still goes as it is drawn."""
        if fast is None:
            return [("inlet", inlet), ("outlet", outlet), slip]
        return [('"(%s)"' % ("inlet|outlet|sides" if floor else "inlet|outlet|sides|floor"), open_)]

    def grounded(name):
        """What the floor says of a field; nothing where it is one more open side."""
        return [("floor", under[name])] if fast is None or floor else []

    field(
        "U",
        "volVectorField",
        "0 1 -1 0 0 0 0",
        stream,
        [
            *ends(
                incoming["U"],
                "type inletOutlet; inletValue uniform (0 0 0); value uniform %s;" % stream,
                "type pressureInletOutletVelocity; value uniform (0 0 0);",
            ),
            *grounded("U"),
            (names, "type noSlip;"),
        ],
    )
    field(
        "p",
        "volScalarField",
        "0 2 -2 0 0 0 0",
        "0",
        [
            *ends(
                "type zeroGradient;",
                "type fixedValue; value uniform 0;",
                "type totalPressure; p0 uniform 0; value uniform 0;",
            ),
            *grounded("p"),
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
                *ends(
                    incoming[name],
                    *["type inletOutlet; inletValue uniform %.9g; value uniform %.9g;" % (value, value)] * 2
                ),
                *grounded(name),
                (names, wall),
            ],
        )
    field(
        "nut",
        "volScalarField",
        "0 2 -1 0 0 0 0",
        "0",
        [
            *ends(*["type calculated; value uniform 0;"] * 3),
            *grounded("nut"),
            (names, "type nutkWallFunction; value uniform 0;"),
        ],
    )


class Walls:
    """The object's own faces in the mesh: where each is, which way it looks, and the cell before it."""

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
        self.owner, self.neighbour = owner, neighbour
        cell = np.concatenate([owner, neighbour])
        faces = np.concatenate([np.arange(len(owner)), np.arange(inner)])
        out = np.concatenate([np.ones(len(owner)), -np.ones(inner)])
        count = np.bincount(cell, minlength=self.cells)
        guess = np.stack([np.bincount(cell, self.middles[faces, k], self.cells) for k in range(3)], 1) / count[:, None]
        volumes = out * ((self.middles[faces] - guess[cell]) * self.areas[faces]).sum(axis=1) / 3.0
        tops = 0.75 * self.middles[faces] + 0.25 * guess[cell]
        self.volumes = total = np.maximum(np.bincount(cell, volumes, self.cells), 1e-300)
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

    def driven(self, case, time, disk, cells):
        """How fast the fluid goes through a rotor the way it pushes, over the cells it pushes in.

        From what goes through the faces of those cells, which is what the solver holds
        to come out as it went in, and not from the speed it has in the middle of each:
        that one jumps wherever a force begins or ends. In a cell nothing is made or
        lost in, the speed added up over it is each face's place times what goes out there.
        """
        import numpy as np

        inner = len(self.neighbour)
        flow = foam.read_field(case, time, "phi", inner)[:inner]
        chosen = np.zeros(self.cells)
        chosen[cells] = 1.0
        # A face between two chosen cells is as much out of the one as into the other. None is a wall's: nothing goes there.
        leaving = flow * (chosen[self.owner[:inner]] - chosen[self.neighbour])
        far = (self.middles[:inner] - disk.center) @ disk.axis
        return float((leaving * far).sum() / self.volumes[cells].sum())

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
                eddies = np.asarray(foam.read_patch(case, time, "nut", name) or [], dtype=float)
                if len(eddies) not in (1, int(mine.sum())):
                    # Its friction left out in silence would be an answer that looks like one.
                    raise support.ToolFailed("OpenFOAM's 'nut' on %s cannot be read" % name)
                thick[mine] += eddies
        friction = thick / self.away * self.size
        return pressure, (pressure * self.size)[:, None] * self.into + friction[:, None] * along

    def y_plus(self, case, time, nu):
        """How far a wall is from the middle of its cell, in the lengths a turbulent one is measured in."""
        import numpy as np

        k = np.maximum(foam.read_field(case, time, "k", self.cells)[self.behind], 0.0)
        return C_MU**0.25 * np.sqrt(k) * self.away / nu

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


def settled(history, pressing, least=0.0):
    """The mean of a history of a force, how far that still moved, and how far the force swings about it.

    Both are over the force itself. One that is next to none, beside `pressing`, what
    the stream presses on the object's shadow with, is held against that instead: what
    a flow leaves of nothing swings as it likes. Of a moment likewise, beside that
    pressing at the end of an arm. And `least` is what it is held against at the least.
    """
    import numpy as np

    history = np.asarray(history, dtype=float)
    mean = history.mean(axis=0)
    scale = max(float(np.linalg.norm(mean)), NO_FORCE * pressing, least)
    if len(history) < 2 or scale <= 0:
        return mean, 0.0, 0.0
    half = len(history) // 2
    moved = float(np.linalg.norm(history[:half].mean(axis=0) - history[-half:].mean(axis=0)))
    swing = float(np.linalg.norm(history - mean, axis=1).max())
    return mean, moved / scale, swing / scale


def swings(pushed, turned, members, pressing, size):
    """How still each load that is reported stood: [(whose it is, which, how far its mean moved, how far it swung)].

    `pushed` and `turned` are the force and the moment on each of `members`, over the
    looks; None is whose the whole object's are, which come first. Members can push
    against each other and leave a force that stands still, and a push can wander over
    the object and leave the same: so it is each of them, and not their sum alone. A
    moment is beside what the stream presses with at the end of an arm of `size`, the
    object's largest dimension: not of the reference length, which is anybody's to
    state. A member's is held against no less than a tenth of the whole's.
    """
    import numpy as np

    found, held = [], {}
    for which, history, scale in (("force", pushed, pressing), ("moment", turned, pressing * size)):
        mean, moved, swing = settled(history.sum(axis=1), scale)
        found.append((None, which, moved, swing))
        held[which] = history, scale, OF_THE_WHOLE * float(np.linalg.norm(mean))
    for index, name in enumerate(members if len(members) > 1 else ()):
        for which, (history, scale, least) in held.items():
            found.append((name, which, *settled(history[:, index], scale, least)[1:]))
    return found


def _trust(message):
    """A finding that says the numbers cannot be relied on: with no `limit`, no `validation:` stands in for it."""
    return {"severity": "error", "message": message}


def _share(request, key, default, what):
    """One of a request's limits as a number that is nought or more, or a refusal that says what it is."""
    try:
        value = float(request.get(key, default))
    except (TypeError, ValueError):
        value = math.nan
    if not value >= 0:
        raise support.ToolFailed("'%s' is %r: it is %s, such as %g" % (key, request[key], what, default))
    return value


class Case:
    """One point of a scenario, in the stream's own axes and in metres: what is in the flow, and what it is asked."""

    def __init__(self, request):
        import flow_shape
        import numpy as np

        self.request = request
        # Read before anything is solved: what is no such number was found out after it.
        self.settled = _share(request, "settled", 0.05, "how far a load may still move, as a part of it")
        self.solved = _share(request, "settled_residual", 0.01, "what the pressure's residual has to be under")
        self.wall_share = _share(
            request, "wall_share", 0.25, "how much of the object may have cells too thick for a wall"
        )
        world, stream = request["world"], request["stream"]
        medium = world["medium"]
        self.density, viscosity = float(medium["density"]), medium.get("viscosity")
        if viscosity is None:
            raise support.ToolFailed("The medium '%s' states no 'viscosity'" % medium.get("material"))
        self.speed, self.nu = float(stream["speed"]), float(viscosity) / self.density
        up = up_of(world)
        self.turn = turn = axes_of(stream["direction"], up)
        self.ground = request.get("ground")
        if self.ground and abs(float(turn[0] @ up)) > 1e-6:
            raise support.ToolFailed(
                "The stream goes into the ground, or out of it: state 'ground: none' for a stream with a 'pitch'"
            )
        members = request.get("bodies") or []
        self.members = members
        own = {
            name: mesh.without_cavities(flow_shape.triangles_of(shape) * 1e-3)
            for name, shape in mesh.members_of(request["wrapped"], members).items()
        }
        beside = {}
        if request.get("surroundings") is not None:
            beside["surroundings"] = flow_shape.triangles_of(request["surroundings"]) * 1e-3
        self.disks = [Disk(each, turn, self.density) for each in request.get("boundary") or [] if each.get("disk")]
        rims = [np.stack([disk.center - disk.radius, disk.center + disk.radius])[None] for disk in self.disks]
        # The same along the scene's axes, which is another box of another size.
        upright = [turn.T @ disk.center + np.asarray([[-disk.radius], [disk.radius]]) for disk in self.disks]
        # Their sizes are along the scene's axes, and so the same from whichever side the stream comes.
        self.size = mesh.extent_of(np.concatenate(list(own.values())))
        self.whole = mesh.extent_of(np.concatenate([*own.values(), *beside.values()]))
        if rims:
            self.whole = max(self.whole, mesh.extent_of(np.concatenate(upright)))
        self.bodies = {name: each @ turn.T for name, each in own.items()}
        self.others = {name: each @ turn.T for name, each in beside.items()}
        self.names = {name: member for name, member in zip(self.bodies, members)}
        self.names["surroundings"] = "what stands beside it"
        corners = np.concatenate([each.reshape(-1, 3) for each in self.bodies.values()])
        self.low, self.high = corners.min(axis=0), corners.max(axis=0)
        every = np.concatenate([each.reshape(-1, 3) for each in [*self.bodies.values(), *self.others.values(), *rims]])
        self.everything = every.min(axis=0), every.max(axis=0)
        self.floor = float(world["ground"]["height"]) * 1e-3 if self.ground else None
        if self.floor is not None and self.low[2] < self.floor - 1e-4:
            raise support.ToolFailed(
                "The object is %s m under the ground it stands on" % support.figures(self.floor - self.low[2])
            )
        self.length = float(request["reference"]["length"])
        self.point = turn @ (np.asarray(request["reference"]["point"], dtype=float) * 1e-3)
        # What moves it fastest: the stream, or what a rotor leaves behind it, which is twice what goes through it.
        self.fast = max([self.speed, *(2.0 * each.induced for each in self.disks)])
        self.turbulent = self.fast * self.length / self.nu >= LAMINAR_BELOW
        profile = medium.get("profile")
        if profile and not self.turbulent:
            raise support.ToolFailed(
                "A wind that is slower near the ground is a turbulent one, and this stream is too slow, or the object "
                "too small, for there to be any turbulence: state a medium with no 'profile'"
            )
        self.wind = Wind(profile, self.speed, self.floor) if profile else None
        # A wind that is slower near the ground is faster than it is stated to be over the height it is stated at. Only the
        # speed of sound is held against that. Whether there is turbulence, and how far out a wall function is one, stay
        # with the speed that is stated, on purpose: a wind with a profile that has none is refused already, and the
        # second is the estimate of a flat plate, which moves by a sixth between the 22 and the 28 m/s of a wind over a carport.
        self.fastest = self.fast
        if self.wind is not None:
            self.fastest = max(self.fast, self.wind.at(float(self.everything[1][2]) - self.floor))
        self.pressing = 0.5 * self.density * self.speed**2 * float(request["silhouette"]["area"]) * 1e-6
        self.pressing = max([self.pressing, sum(each.thrust for each in self.disks)])
        self.shadow = mesh.shadow_of(np.concatenate([*self.bodies.values(), *self.others.values()]))
        self.survey = mesh.Survey(self.bodies, self.others, self.floor)

    @property
    def mach(self):
        """How fast the stream is, where it is fastest, beside the speed of sound in it, for a gas; None for a liquid."""
        if self.density >= GAS_BELOW:
            return None
        return self.fastest / math.sqrt(RATIO_OF_HEATS * ATMOSPHERE / self.density)

    def box(self, mesh_size):
        """The box it is solved in, with its cells: refused where what stands in it is most of a duct."""
        box = mesh.Box(self.low, self.high, self.everything, self.floor, self.size, self.whole, mesh_size)
        self.blockage = self.shadow / box.section
        if self.blockage > BLOCKAGE:
            raise support.ToolFailed(
                "What stands in the stream fills %.1f %% of it as it is solved" % (100.0 * self.blockage)
            )
        across, finer = float(self.request.get("cells_across", 3)), int(self.request.get("thin_levels", 2))
        box.resolve(self.survey, across, finer)
        box.sweep(self.disks)
        return box


class Answer:
    """What one mesh of a case came to, in the stream's axes."""

    def __init__(self, asked, case, mesh_size, iterations):
        import numpy as np

        self.box = box = asked.box(mesh_size)
        clear(case)
        surfaces = {}
        for name, triangles in {**asked.bodies, **asked.others}.items():
            surfaces[name] = "%s.stl" % name
            mesh.write_stl(os.path.join(case, "constant", "triSurface", surfaces[name]), name, triangles)
        mesh.write_dictionaries(case, box, surfaces)
        _write_solver(
            case,
            asked.request,
            asked.speed,
            asked.nu,
            list(surfaces),
            asked.ground,
            asked.turbulent,
            asked.wind,
            None if asked.wind is None else box.high[2] - asked.floor,
            None if asked.speed > 0 else asked.fast,
        )
        foam.run(case, "blockMesh")
        foam.run(case, "surfaceFeatureExtract")
        foam.run(case, "snappyHexMesh", "-overwrite")
        # snappyHexMesh leaves fields of its own beside ours, which the solver has no use for.
        for left in ("cellLevel", "pointLevel", "thickness", "nSurfaceLayers", "thicknessFraction"):
            extra = os.path.join(case, "0", left)
            if os.path.exists(extra):
                os.remove(extra)

        swept = _write_disks(case, asked.disks, box, asked.density) if asked.disks else []

        patches = foam.read_boundary(case)
        self.met = [name for name in asked.bodies if patches.get(name, (None, 0, 0))[2]]
        lost = [name for name in asked.bodies if name not in self.met and name not in asked.survey.hidden]
        if lost or not self.met:
            raise support.ToolFailed(
                "The mesh has nothing of %s: make 'mesh_size' smaller than the thinnest of the object"
                % ", ".join(asked.names.get(each, "the object") for each in lost or asked.bodies)
            )
        self.walls = walls = Walls(case, self.met)
        self.members = [asked.names[name] for name in self.met] if asked.members else []
        density, count = asked.density, len(self.met)
        allowed = asked.solved
        times, pushed, turned, pressures = [], [], [], []
        for time, residual, still in _solve(case, iterations):
            pressure, force = walls.load(case, time, asked.nu, asked.turbulent)
            turning = np.cross(walls.at - asked.point, force * density)
            times.append(int(time))
            pushed.append([(force[walls.whose == index] * density).sum(axis=0) for index in range(count)])
            turned.append([turning[walls.whose == index].sum(axis=0) for index in range(count)])
            pressures.append(pressure * density)
            self.time, self.residual, self.still = time, residual, still
            if still or (
                len(times) >= LOOKS
                and (residual is None or residual < allowed)
                and all(each[3] < STILL for each in self.swung(pushed[-LOOKS:], turned[-LOOKS:], asked))
            ):
                break
        # What it came to where it stands still, and otherwise what it went through over the last of the iterations.
        # What it was on the way there is no part of it.
        looked = 1 if still else LOOKS if times[-1] < iterations else sum(t > times[-1] * (1 - TAIL) for t in times)
        self.pushed, self.turned = np.asarray(pushed[-looked:]), np.asarray(turned[-looked:])
        self.pressure = np.mean(pressures[-looked:], axis=0)
        self.window = times[-1] - times[-looked]
        self.force, self.moved, self.swing = settled(self.pushed.sum(axis=1), asked.pressing)
        self.loads = self.swung(self.pushed, self.turned, asked)
        if not np.isfinite(self.force).all() or float(np.linalg.norm(self.force)) > ABSURD * asked.pressing:
            raise support.ToolFailed(GREW)
        self.moment = self.turned.sum(axis=1).mean(axis=0)
        self.wall = walls.y_plus(case, time, asked.nu) if asked.turbulent else None
        # How fast the fluid goes through each rotor the way it pushes, as the last iteration has it.
        self.through = [walls.driven(case, self.time, disk, cells) for disk, cells in zip(asked.disks, swept)]

    def swung(self, pushed, turned, asked):
        """How still each load of this answer stood over some looks at them ('swings')."""
        import numpy as np

        return swings(np.asarray(pushed), np.asarray(turned), self.members, asked.pressing, asked.size)

    def over(self, limit):
        """The loads of it that had not settled to within `limit`, as 'swings' has them, the worst of them first."""
        # By what each was off, and not by how many times what is allowed, which may be nothing.
        by = sorted(self.loads, key=lambda each: -max(each[2], each[3] / SWING))
        return [each for each in by if each[2] > limit or each[3] > SWING * limit]

    def restless(self, asked):
        """What members bear that had not settled, of an answer that is no worse for it otherwise.

        As {member: {which load: how far off}}, over what each is held against, and as a warning that says the
        same. None of it where the flow stood still, or where too little was looked at to tell.
        """
        limit = asked.settled
        over = [] if self.still or len(self.pushed) < FEWEST else [each for each in self.over(limit) if each[0]]
        found = {}
        for member, which, moved, swing in over:
            found.setdefault(member, {})[which] = max(moved, swing)
        if not found:
            return found, []
        said = [
            "the %s on '%s' moved by %.1f %% and swung by %.1f %%" % (w, m, 100 * a, 100 * b) for m, w, a, b in over
        ]
        more = "; and %d more, which 'bodies' has" % (len(said) - NAMED) if len(said) > NAMED else ""
        return found, [
            "What some members bear did not settle, and is not to be relied on: over the last %d iterations %s%s. That is of "
            "each itself, or of a tenth of what the whole object bears where that is more, with %.1f %% and %.1f %% allowed. "
            "What is said of the whole object is no worse for it. Raise 'iterations_around', or refine the mesh "
            "('mesh_size')" % (self.window, "; ".join(said[:NAMED]), more, 100 * limit, 100 * SWING * limit)
        ]

    def untrusted(self, asked):
        """What says that these numbers are not to be relied on, as findings."""
        request, findings = asked.request, []
        limit = asked.settled
        if not self.still:
            count = len(self.pushed)
            # The whole object's: what a member bears is no part of what is asked of the object, and is warned of ('restless').
            over = [each for each in self.over(limit) if each[0] is None]
            if count < FEWEST:
                findings.append(
                    _trust(
                        "The force was looked at %d time(s), which says nothing of whether it had settled. Raise "
                        "'iterations_around'" % count
                    )
                )
            elif over:
                _whole, which, moved, swing = over[0]
                findings.append(
                    _trust(
                        "The %s did not settle: over the last %d iterations its mean still moved by %.1f %% of it, "
                        "with %.1f %% allowed, and it swung by %.1f %% about that, with %.1f %% allowed%s. Raise "
                        "'iterations_around', or refine the mesh ('mesh_size')"
                        % (
                            which,
                            self.window,
                            100 * moved,
                            100 * limit,
                            100 * swing,
                            100 * SWING * limit,
                            "; nor did the %s" % over[1][1] if len(over) > 1 else "",
                        )
                    )
                )
            allowed = asked.solved
            if self.residual is not None and self.residual > allowed:
                findings.append(
                    _trust(
                        "The equations are not solved: the pressure's residual was still %.2g after %s iterations, "
                        "with %.2g allowed" % (self.residual, self.time, allowed)
                    )
                )
        across = float(request.get("cells_across", 3))
        for what, cells in self.box.unresolved(asked.survey, across, asked.names)[:1]:
            findings.append(
                _trust(
                    "The mesh is too coarse for the object: %s has %.1f cells across it, and %s are the fewest that "
                    "say anything of the flow there. Refine the mesh ('mesh_size'), or let it be refined further "
                    "where the object is thin ('thin_levels')" % (what, cells, support.figures(across))
                )
            )
        if asked.wind is not None and not asked.wind.least and asked.wind.rough >= 0.5 * self.box.base:
            findings.append(
                _trust(
                    "The ground's roughness length, %s mm, is no less than how high the lowest cells on it stand, and "
                    "no wind of that law blows there: what makes such a ground rough is taller than the object. State a "
                    "smoother one, and put what stands round the object into the scene"
                    % support.figures(asked.wind.rough * 1e3)
                )
            )
        if self.wall is not None:
            beyond = self.beyond(asked)
            most = asked.wall_share
            if beyond > most:
                findings.append(
                    _trust(
                        "The cells on %.0f %% of the object are too thick for the wall function that stands for what "
                        "is under them, with %.0f %% allowed: friction, and where a rounded surface lets the stream "
                        "go, are not to be believed. Refine the mesh ('mesh_size')" % (100 * beyond, 100 * most)
                    )
                )
        return findings

    def reach(self, asked):
        """How far from a wall a wall function is one, in the lengths a turbulent wall is measured in."""
        import numpy as np

        # A boundary layer's own thickness over a flat plate, and the friction under it (Prandtl's one-fifth laws).
        reynolds = asked.fast * asked.length / asked.nu
        layer = 0.37 * asked.length * reynolds**-0.2
        friction = asked.fast * np.sqrt(0.5 * 0.0592 * reynolds**-0.2)
        return max(Y_PLUS[1], IN_LAYER * layer * friction / asked.nu)

    def beyond(self, asked):
        """How much of the surface has its cells further out than that."""
        far = self.wall > self.reach(asked)
        return float(self.walls.size[far].sum() / self.walls.size.sum())


def analyse(request, case, hand_over):
    """The scenario at one point, solved in `case`: the answer `cfd_openfoam.process` gives.

    `hand_over` takes the object's surface: its points in the scene's frame, in
    metres, its triangles, and the pressure on each, in Pa.
    """
    import numpy as np

    asked = Case(request)
    mesh_size, iterations = float(request.get("mesh_size", 0.05)), int(request.get("iterations_around", 1000))
    findings, coarser = [], None
    if request.get("mesh_study", True):
        try:
            coarser = Answer(asked, case, 2.0 * mesh_size, iterations)
        except support.ToolFailed as e:
            findings.append(
                _trust(
                    "What another mesh would answer is not known: twice as coarse, it could not be solved: %s"
                    % str(e).splitlines()[0]
                )
            )
    found = Answer(asked, case, mesh_size, iterations)
    walls, turn = found.walls, asked.turn
    points, triangles, faces = walls.triangles()
    hand_over(points @ turn, triangles, found.pressure[faces])

    def scene(vector):
        return [float(each) for each in turn.T @ vector]

    measured = {
        "force": scene(found.force),
        "moment": scene(found.moment),
        "peak_pressure": float(found.pressure.max()),
        "min_pressure": float(found.pressure.min()),
    }
    if asked.members:
        measured["bodies"] = {member: {"force": [0.0, 0.0, 0.0], "moment": [0.0, 0.0, 0.0]} for member in asked.members}
        for index, name in enumerate(found.met):
            measured["bodies"][asked.names[name]] = {
                "force": scene(found.pushed[:, index].mean(axis=0)),
                "moment": scene(found.turned[:, index].mean(axis=0)),
            }
    restless, warnings = found.restless(asked)
    for member, loads in restless.items():
        # Beside the numbers it is of, for whoever reads those: a scenario that takes one of them for its own load too.
        measured["bodies"][member]["unsettled"] = loads
    if asked.disks:
        along = [asked.speed * float(disk.axis[0]) for disk in asked.disks]
        measured["induced_speed"] = max(each - own for each, own in zip(found.through, along))
        measured["ideal_power"] = sum(disk.thrust * each for disk, each in zip(asked.disks, found.through))
        measured["disk_loading"] = sum(each.thrust for each in asked.disks) / sum(
            math.pi * each.radius**2 for each in asked.disks
        )
    quality = {
        "cells": walls.cells,
        "cell_size": found.box.cell(found.box.level) * 1e3,
        "iterations": int(found.time),
        "residual": found.residual,
        "blockage": 100.0 * float(asked.blockage),
        "force_drift": found.moved,
        "force_swing": found.swing,
    }
    if found.wall is not None:
        quality["y_plus"] = float((found.wall * walls.size).sum() / walls.size.sum())
        quality["beyond_wall_function"] = 100.0 * found.beyond(asked)
    findings += found.untrusted(asked)
    if coarser is not None:
        scale = max(float(np.linalg.norm(found.force)), NO_FORCE * asked.pressing)
        change = float(np.linalg.norm(found.force - coarser.force)) / scale
        quality["mesh_sensitivity"] = 100.0 * change
        most = float(request.get("mesh_sensitivity", 0.10))
        if change > most:
            findings.append(
                _trust(
                    "The answer depends on the mesh: a mesh twice as coarse gives a force %.0f %% from this one's, "
                    "with %.0f %% allowed. Refine it ('mesh_size') until it stops moving" % (100 * change, 100 * most)
                )
            )
    if asked.mach is not None and asked.mach > MACH:
        findings.append(
            _trust(
                "The stream goes at %.2f of the speed of sound, and past %.1f a gas is squeezed by what it goes round: "
                "this solves one that is not" % (asked.mach, MACH)
            )
        )
    notes = [
        (
            "%s N along the stream at %s m/s, %s, over %d cells and %s iterations"
            if asked.speed > 0
            else "%s N, where the stream stands still and the rotors leave the fluid at %s m/s, %s, over %d cells and %s "
            "iterations"
        )
        % (
            support.figures(found.force[0] if asked.speed > 0 else np.linalg.norm(found.force), 4),
            support.figures(asked.fast if asked.speed == 0 else asked.speed, 4),
            "k-omega SST" if asked.turbulent else "laminar",
            walls.cells,
            found.time,
        )
    ]
    if asked.disks:
        notes.append(
            "%d rotor%s, %s N on the fluid in all, spread evenly over what each sweeps and with no swirl. The thrust is "
            "not in the force on the object, which is what the fluid does to its surface"
            % (
                len(asked.disks),
                "" if len(asked.disks) == 1 else "s",
                support.figures(sum(each.thrust for each in asked.disks), 4),
            )
        )
    if asked.wind is not None:
        notes.append(
            "The wind is slower near the ground: %s m/s is %s m over it, and it goes at %s m/s at the top of the "
            "object, over ground of a roughness length of %s mm%s"
            % (
                support.figures(asked.speed, 4),
                support.figures(asked.wind.height),
                support.figures(asked.wind.at(asked.high[2] - asked.floor), 4),
                support.figures(asked.wind.rough * 1e3),
                (
                    ", and no slower than its %s m/s at %s m"
                    % (support.figures(asked.wind.at(0.0), 4), support.figures(asked.wind.least))
                    if asked.wind.least
                    else ""
                ),
            )
        )
    if asked.survey.hidden:
        notes.append(
            "Inside the others, out of the stream and pushed by none of it: %s"
            % ", ".join(asked.names.get(each, "the object") for each in asked.survey.hidden)
        )
    return {
        "success": True,
        "findings": findings,
        "warnings": warnings,
        "measurements": measured,
        "quality": quality,
        "notes": notes,
    }


def _residual(log):
    """What the pressure's equation was still out by as the last iteration began on it, before any of its correctors."""
    last = log.rfind("\nTime = ")
    found = re.search(r"Solving for p, Initial residual = ([-+\d.eE]+)", log[max(last, 0) :])
    return float(found.group(1)) if found else None


def clear(case):
    """Take away what an earlier run left in a case kept for debugging: a mesh is made at the last time there is."""
    for left in ["constant", "system"] + [each for each in os.listdir(case) if re.fullmatch(r"\d+(\.\d+)?", each)]:
        shutil.rmtree(os.path.join(case, left), ignore_errors=True)
