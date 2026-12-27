#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""Finding OpenFOAM, running it, and reading what it wrote.

Everything in `cfd_openfoam.py` that is about OpenFOAM rather than about the
flow: where an installation is, how its environment is entered, how a case
directory is laid out, and how its ASCII output is read back without OpenFOAM
being importable from Python at all.

**Which OpenFOAM.** The OpenCFD/ESI lineage (openfoam.com, versions named like
`v2412`), which is the one Debian, conda-forge and the official `opencfd/*`
images ship, and which still has `simpleFoam`. The openfoam.org lineage replaced
its solvers with `foamRun` modules in version 11, takes a different set of
dictionaries, and is not supported -- finding only `foamRun` is reported as
that, rather than as no OpenFOAM at all.

**Where it is.** An OpenFOAM installation is not a program on `PATH` so much as
an environment: its `etc/bashrc` sets two dozen variables and only then are the
applications runnable. So what is looked for is that file -- named by
`PARTCAD_OPENFOAM_BASHRC`, or in the places each distribution puts it -- and the
environment it produces is captured once and handed to every command. A shell
that has already sourced it (`WM_PROJECT_DIR` set, `simpleFoam` on `PATH`) is
used as it stands.

**What a run leaves.** The case directory and the mesh gmsh made, kept in
PartCAD's record of the run before the case is deleted ('keep'), and what the
run worked out, as values in the same record: the boundary surface, with a
value per triangle of it - its cell's ('boundary_surface', 'put_field'). PartCAD
colours that; nothing here draws.
"""

import glob
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile

# The meta-wrapper's directory is on 'sys.path' when PartCAD runs a script, and
# 'cae_support' lives there: what every implementation does around its solver.
import cae_support as support  # noqa: E402

BASHRC_ENV = "PARTCAD_OPENFOAM_BASHRC"

# Where each way of installing OpenFOAM puts its 'etc/bashrc', most specific
# first. Globs, because the version is in the directory name.
BASHRC_CANDIDATES = (
    # Debian and Ubuntu's own 'openfoam' package.
    "/usr/share/openfoam/etc/bashrc",
    # OpenCFD's .deb packages ('openfoam2412') and their Docker images.
    "/usr/lib/openfoam/openfoam*/etc/bashrc",
    # A source build, or an unpacked binary release.
    "/opt/openfoam*/etc/bashrc",
    "/opt/OpenFOAM*/etc/bashrc",
    os.path.expanduser("~/openfoam/openfoam*/etc/bashrc"),
    os.path.expanduser("~/OpenFOAM/OpenFOAM-*/etc/bashrc"),
)

# What the analysis runs. Checked for together, so that a broken installation
# is reported as the application it is missing.
APPLICATIONS = ("gmshToFoam", "polyDualMesh", "simpleFoam")

_environment = None


def _conda_bashrc():
    """The 'etc/bashrc' of an OpenFOAM conda-forge installed into this environment."""
    prefix = os.environ.get("CONDA_PREFIX") or sys.prefix
    candidate = os.path.join(prefix, "etc", "bashrc")
    return (
        candidate
        if os.path.isfile(candidate) and "openfoam" in open(candidate, errors="ignore").read().lower()
        else None
    )


def find_bashrc():
    """The 'etc/bashrc' of the OpenFOAM to run, or None when the shell already has one."""
    named = os.environ.get(BASHRC_ENV)
    if named:
        if os.path.isfile(named):
            return named
        raise support.ToolMissing("%s points at something that is not a file: %s" % (BASHRC_ENV, named))
    if os.environ.get("WM_PROJECT_DIR") and shutil.which("simpleFoam"):
        return None
    conda = _conda_bashrc()
    if conda:
        return conda
    for pattern in BASHRC_CANDIDATES:
        found = sorted(glob.glob(pattern))
        if found:
            # The newest of several side by side: names sort by version.
            return found[-1]
    raise support.ToolMissing(
        "OpenFOAM is not available on this %s-%s machine. Two ways to have it: run with a container "
        "runtime available, which gets the image named by 'dockerImage:' in partcad.yaml and carries "
        "OpenFOAM -- or install it here: 'apt install openfoam' on Debian and Ubuntu, OpenCFD's packages "
        "from openfoam.com, or 'conda install -c conda-forge openfoam' on x86_64 Linux. Then either source "
        "its etc/bashrc before starting PartCAD, or point %s at it. Searched: %s"
        % (platform.system(), platform.machine(), BASHRC_ENV, ", ".join(BASHRC_CANDIDATES))
    )


def environment():
    """The environment OpenFOAM's applications run in, captured once."""
    global _environment
    if _environment is not None:
        return _environment

    bashrc = find_bashrc()
    if bashrc is None:
        env = dict(os.environ)
    else:
        bash = shutil.which("bash")
        if not bash:
            raise support.ToolMissing("OpenFOAM's environment is a bash script, and there is no bash here")
        # Sourced in a shell of its own and read back as NUL-separated pairs,
        # so a variable holding a newline cannot split into two. The bashrc
        # prints nothing worth keeping and may return non-zero over an optional
        # component it could not find; whether it worked is whether the
        # applications are found afterwards.
        #
        # The path goes in through the environment, and the positional
        # parameters are emptied before the source: OpenFOAM's bashrc reads
        # its arguments as settings to apply ('WM_COMPILER=Clang'), and handed
        # its own path as one it does not finish.
        completed = subprocess.run(
            [bash, "-c", 'set --; source "$PARTCAD_OPENFOAM_SOURCE" >/dev/null 2>&1; env -0'],
            capture_output=True,
            stdin=subprocess.DEVNULL,
            env=dict(os.environ, PARTCAD_OPENFOAM_SOURCE=bashrc),
            timeout=120,
        )
        env = {}
        for pair in completed.stdout.split(b"\0"):
            if b"=" in pair:
                key, _, value = pair.partition(b"=")
                env[key.decode(errors="replace")] = value.decode(errors="replace")
        if not env:
            raise support.ToolMissing("Sourcing %s produced no environment: %s" % (bashrc, completed.stderr[-500:]))

    path = env.get("PATH", "")
    missing = [name for name in APPLICATIONS if not shutil.which(name, path=path)]
    if missing:
        if shutil.which("foamRun", path=path):
            raise support.ToolMissing(
                "The OpenFOAM found here is the openfoam.org lineage, whose solvers are 'foamRun' modules: "
                "this package drives the OpenCFD lineage (openfoam.com), which has 'simpleFoam'. Install that "
                "one, or run with a container runtime, which gets the image this package names"
            )
        raise support.ToolMissing(
            "The OpenFOAM found here (%s) has no %s on its PATH" % (bashrc or "this shell's", ", ".join(missing))
        )
    _environment = env
    return env


def _die_with_us():
    """In a solver about to start: have the kernel end it when what started it is gone, however that went.

    A run that is stopped has its script killed, and a solver it had started went
    on for as long as it had iterations left, with nobody to read what it came to.
    """
    import ctypes

    try:
        ctypes.CDLL(None).prctl(1, 9)  # PR_SET_PDEATHSIG, SIGKILL
    except (AttributeError, OSError):
        pass


def run(case, application, *arguments, log=None):
    """Run one OpenFOAM application on a case and return what it printed.

    Every application is run with '-case', and its output kept in the case as
    'log.<application>', which is where anybody debugging one would look first.
    A non-zero exit is a 'ToolFailed' carrying the end of that log: OpenFOAM's
    errors are a 'FOAM FATAL ERROR' block a few lines from the bottom, and
    that block is the whole of what a user needs to read.
    """
    env = environment()
    log = os.path.join(case, log or "log." + application)
    with open(log, "w") as f:
        completed = subprocess.run(
            [application, *arguments, "-case", case],
            stdout=f,
            stderr=subprocess.STDOUT,
            preexec_fn=_die_with_us if sys.platform.startswith("linux") else None,
            # OpenFOAM asks the shell where it is, and doubts it when the two differ.
            env=dict(env, PWD=os.path.realpath(case)),
            cwd=case,
        )
    text = open(log, errors="replace").read()
    if completed.returncode != 0:
        tail = "\n".join(text.strip().splitlines()[-25:])
        raise support.ToolFailed("%s failed (exit %d):\n%s" % (application, completed.returncode, tail))
    return text


# --------------------------------------------------------------------------- #
# Writing a case                                                              #
# --------------------------------------------------------------------------- #

_HEADER = """FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
    object      %s;
}
"""


# How a `controlDict` has the directory of a time named: as the iteration it is of. By itself OpenFOAM writes six digits
# of it, and the millionth as '1e+06'.
TIMES = "timeFormat      general;\ntimePrecision   12;\n"


def kept_in(case):
    """Where a run's case goes: `case`, or a directory of its own under `PARTCAD_OPENFOAM_CASE`, for who looks at one.

    Its own, because several runs may be made at once - a check of two objects is -
    and one would clear away what another was solving.
    """
    kept = os.environ.get("PARTCAD_OPENFOAM_CASE")
    if not kept:
        return case
    os.makedirs(kept, exist_ok=True)
    return tempfile.mkdtemp(prefix="run-", dir=kept)


def write(case, relative, cls, body):
    """One dictionary of a case, with the header every OpenFOAM file starts with."""
    path = os.path.join(case, relative)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(_HEADER % (cls, os.path.basename(relative)))
        f.write(body)
    return path


def retype_patches(case, walls):
    """Make the named patches walls: gmshToFoam makes every patch a plain 'patch'.

    A wall is not a patch with a no-slip condition on it: OpenFOAM computes wall
    distances and wall functions from the type, and 'noSlip' refuses a patch
    that is not one.
    """
    path = os.path.join(case, "constant", "polyMesh", "boundary")
    text = open(path).read()
    for name in walls:
        text = re.sub(
            r"(\n\s*%s\s*\{[^}]*?\btype\s+)patch;" % re.escape(name),
            r"\1wall;",
            text,
            count=1,
        )
    with open(path, "w") as f:
        f.write(text)


# --------------------------------------------------------------------------- #
# Reading what it wrote                                                       #
# --------------------------------------------------------------------------- #

_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

# A value of a field as OpenFOAM writes one: a number, or what C++ writes for
# one that is not -- 'nan', '-nan', 'inf'. Read as what it is, so that a cell
# whose value diverged keeps its place in the list rather than shifting every
# value after it onto the wrong cell; whether it can be judged or drawn is the
# caller's to say.
_VALUE = r"[-+]?(?:(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[nN][aA][nN]|[iI][nN][fF](?:[iI][nN][iI][tT][yY])?)"


def _content(path):
    """A file's text without comments and without its FoamFile header."""
    text = open(path, errors="replace").read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    return re.sub(r"FoamFile\s*\{[^}]*\}", "", text, count=1)


def _class_of(path):
    """The 'class' a file's FoamFile header declares, after OpenFOAM's banner."""
    with open(path, errors="replace") as f:
        match = re.search(r"FoamFile\s*\{[^}]*?\bclass\s+(\w+)\s*;", f.read(4096))
    return match.group(1) if match else None


def _list_after(text, start=0):
    """The count and the body of the first 'N ( ... )' list at or after 'start'."""
    match = re.compile(r"(\d+)\s*\(").search(text, start)
    if not match:
        raise support.ToolFailed("OpenFOAM wrote a list this cannot read")
    count = int(match.group(1))
    depth, index = 1, match.end()
    while depth and index < len(text):
        character = text[index]
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
        index += 1
    return count, text[match.end() : index - 1], index


def read_points(case):
    """The mesh's points, in metres, as a list of (x, y, z)."""
    count, body, _ = _list_after(_content(os.path.join(case, "constant", "polyMesh", "points")))
    points = [tuple(float(v) for v in m) for m in re.findall(r"\((%s)\s+(%s)\s+(%s)\)" % ((_NUMBER,) * 3), body)]
    return points[:count]


def read_faces(case):
    """The mesh's faces, each a list of point indices."""
    text = _content(os.path.join(case, "constant", "polyMesh", "faces"))
    if _class_of(os.path.join(case, "constant", "polyMesh", "faces")) == "faceCompactList":
        # Two lists: where each face starts in the second, then every face's
        # points end to end.
        count, offsets, end = _list_after(text)
        _, labels, _ = _list_after(text, end)
        offsets = [int(v) for v in offsets.split()]
        labels = [int(v) for v in labels.split()]
        return [labels[offsets[k] : offsets[k + 1]] for k in range(count - 1)]
    count, body, _ = _list_after(text)
    # By token rather than by line: a face of up to ten points is written as
    # '4(1 2 3 4)' on one line, and a longer one -- which a polyhedral dual
    # mesh has plenty of -- as its count, then '(' and its points on lines of
    # their own.
    tokens = re.findall(r"\(|\)|[^\s()]+", body)
    faces, index = [], 0
    while index < len(tokens) and len(faces) < count:
        size = int(tokens[index])
        faces.append([int(token) for token in tokens[index + 2 : index + 2 + size]])
        index += size + 3
    return faces


def read_owner(case):
    """The cell each face belongs to."""
    count, body, _ = _list_after(_content(os.path.join(case, "constant", "polyMesh", "owner")))
    return [int(v) for v in body.split()][:count]


def read_neighbour(case):
    """The cell on the other side of each internal face, which OpenFOAM numbers before every boundary face."""
    count, body, _ = _list_after(_content(os.path.join(case, "constant", "polyMesh", "neighbour")))
    return [int(v) for v in body.split()][:count]


def read_boundary(case):
    """Patch name -> (type, first face, number of faces)."""
    text = _content(os.path.join(case, "constant", "polyMesh", "boundary"))
    patches = {}
    for name, body in re.findall(r"([A-Za-z_][\w.-]*)\s*\{([^}]*)\}", text):
        kind = re.search(r"\btype\s+(\w+);", body)
        faces = re.search(r"\bnFaces\s+(\d+);", body)
        start = re.search(r"\bstartFace\s+(\d+);", body)
        if kind and faces and start:
            patches[name] = (kind.group(1), int(start.group(1)), int(faces.group(1)))
    return patches


def _values(body, vector):
    if vector:
        return [tuple(float(v) for v in m) for m in re.findall(r"\((%s)\s+(%s)\s+(%s)\)" % ((_VALUE,) * 3), body)]
    return [float(v) for v in re.findall(_VALUE, body)]


def read_cells(case, time, name, count):
    """A field's value in every cell, as written at 'time'."""
    text = _content(os.path.join(case, time, name))
    vector = _class_of(os.path.join(case, time, name)) == "volVectorField"
    uniform = re.search(r"internalField\s+uniform\s+(\([^)]*\)|%s)\s*;" % _VALUE, text)
    if uniform:
        value = _values(uniform.group(1), vector)
        return [value[0]] * count
    start = re.search(r"internalField\s+nonuniform\s+List<\w+>", text)
    if not start:
        raise support.ToolFailed("The field '%s' at time %s holds no values this can read" % (name, time))
    _, body, _ = _list_after(text, start.end())
    return _values(body, vector)[:count]


def read_patch(case, time, name, patch):
    """A field's values on one patch, as written at 'time', or None when it wrote none."""
    text = _content(os.path.join(case, time, name))
    block = re.search(r"\n\s*%s\s*\{" % re.escape(patch), text)
    if not block:
        return None
    rest = text[block.end() :]
    value = re.search(r"\bvalue\s+(uniform\s+(%s)|nonuniform\s+List<\w+>)" % _VALUE, rest[: rest.find("}") + 1])
    if not value:
        return None
    if value.group(2) is not None:
        return [float(value.group(2))]
    _, body, _ = _list_after(rest, value.end())
    return _values(body, False)


def face_area(points, face):
    """The area of one face: half the magnitude of the sum of its edges' cross products.

    That is the magnitude of OpenFOAM's own face area vector, which it sums
    from triangles fanned about the face's centre: the centre drops out of that
    sum, so a face that is not quite flat -- a polyhedral dual mesh has them
    wherever a wall curves -- measures the same here as it does to the solver.
    The corners are taken relative to the first, so that a small face far from
    the origin is not the difference of two large numbers.
    """
    x0, y0, z0 = points[face[0]]
    corners = [(x - x0, y - y0, z - z0) for x, y, z in (points[k] for k in face)]
    sx = sy = sz = 0.0
    for (ax, ay, az), (bx, by, bz) in zip(corners, corners[1:] + corners[:1]):
        sx += ay * bz - az * by
        sy += az * bx - ax * bz
        sz += ax * by - ay * bx
    return 0.5 * (sx * sx + sy * sy + sz * sz) ** 0.5


def developed_profile(case, name, mesh=None):
    """How fast a slow flow goes through each face of a patch, over its mean: that of a long duct of the patch's shape.

    Far down a straight duct the flow is laminar and no longer changes, and what it does over a cross-section has one
    answer whatever the fluid is: its second derivatives add up to the same everywhere, and it stands still at the rim.
    That is solved here on the patch's own faces, each with its neighbours over the edges they share, so it is a
    parabola in a round bore and what it should be in any other. The mean, by area, is 1.
    `mesh` is its points and its faces, for a caller that asks about more than one patch of it.
    """
    import numpy as np

    points, faces = mesh or (read_points(case), read_faces(case))
    points = np.asarray(points)
    start, count = read_boundary(case).get(name, (None, 0, 0))[1:]
    if not count:
        raise support.ToolFailed("The mesh has nothing of the inlet '%s'" % name)
    centres, areas, looks, edges = np.zeros((count, 3)), np.zeros(count), np.zeros((count, 3)), {}
    for index, face in enumerate(faces[start : start + count]):
        corners = points[face]
        following = np.roll(corners, -1, axis=0)
        middle = corners.mean(axis=0)
        pieces = 0.5 * np.cross(corners - middle, following - middle)
        looks[index] = pieces.sum(axis=0)
        areas[index] = np.linalg.norm(looks[index])
        share = np.linalg.norm(pieces, axis=1)
        centres[index] = ((corners + following + middle) / 3.0 * share[:, None]).sum(axis=0) / share.sum()
        for here, there in zip(face, face[1:] + face[:1]):
            edges.setdefault((min(here, there), max(here, there)), []).append(index)
    # Across each edge: how long it is, over how far apart what it is between is.
    held, one, other, shared = np.zeros(count), [], [], []
    for (here, there), sides in edges.items():
        along = points[there] - points[here]
        long = np.linalg.norm(along)
        if len(sides) == 2:
            one.append(sides[0])
            other.append(sides[1])
            shared.append(long / np.linalg.norm(centres[sides[1]] - centres[sides[0]]))
        else:
            apart = np.linalg.norm(np.cross(centres[sides[0]] - points[here], along)) / long
            held[sides[0]] += long / max(apart, 1e-300)
    one, other, shared = np.asarray(one, dtype=int), np.asarray(other, dtype=int), np.asarray(shared)
    diagonal = held + np.bincount(one, shared, count) + np.bincount(other, shared, count)

    def spread(speeds):
        return (
            diagonal * speeds
            - np.bincount(one, shared * speeds[other], count)
            - np.bincount(other, shared * speeds[one], count)
        )

    # Conjugate gradients: what is asked is symmetric, and as large as the patch has faces.
    speeds, left = np.zeros(count), areas.copy()
    towards = eased = left / diagonal
    was = left @ eased
    for _step in range(10 * count + 10):
        moved = spread(towards)
        by = was / (towards @ moved)
        speeds, left = speeds + by * towards, left - by * moved
        if np.linalg.norm(left) <= 1e-9 * np.linalg.norm(areas):
            break
        eased = left / diagonal
        now = left @ eased
        towards, was = eased + now / was * towards, now
    return speeds * areas.sum() / (speeds @ areas), areas, looks / areas[:, None]


def patch_areas(case, patches):
    """Patch name -> the area of each of its faces, in the order its values are written in.

    In square metres, since the mesh is. A patch the mesh does not have -- a
    condition gmsh found no surface for -- has no faces.
    """
    points = read_points(case)
    faces = read_faces(case)
    boundary = read_boundary(case)
    areas = {}
    for name in patches:
        _kind, start, count = boundary.get(name, (None, 0, 0))
        areas[name] = [face_area(points, faces[k]) for k in range(start, start + count)]
    return areas


def patch_mean(case, time, name, patches, areas):
    """The area-weighted mean of a scalar field over the faces of some patches, or None when it cannot be had.

    `areas` is what 'patch_areas()' answered. A patch written as one uniform
    value holds it on every face. One with no faces is not there and adds
    nothing; one whose values are missing, or do not number its faces, makes
    the mean unknown rather than a mean of the others -- an average of two
    inlets with one left out is a different number, not a rougher one.
    """
    total = weighted = 0.0
    for patch in patches:
        faces = areas.get(patch) or []
        if not faces:
            continue
        values = read_patch(case, time, name, patch)
        if values is not None and len(values) == 1:
            values = values * len(faces)
        if values is None or len(values) != len(faces):
            return None
        total += sum(faces)
        weighted += sum(value * area for value, area in zip(values, faces))
    return weighted / total if total else None


def latest_time(case):
    """The newest time directory a solver wrote, as its name."""
    times = [entry for entry in os.listdir(case) if re.fullmatch(r"[0-9.eE+-]+", entry) and entry != "0"]
    if not times:
        raise support.ToolFailed("OpenFOAM wrote no result at all")
    return max(times, key=float)


def boundary_surface(case, patches=None):
    """The boundary of the mesh as triangles: '(points, triangles, cells)'.

    'points' are the mesh's own points the boundary uses, each once, in metres
    and in the part's frame -- the mesh is the part's, scaled -- and 'triangles'
    each boundary face fanned about its first point, as indices into them.
    'cells' is the cell behind each triangle: the one its face belongs to. A
    cell-centred solver has no value at a point of the boundary, only in that
    cell, so a field on this surface is one value per triangle, its cell's --
    which is the honest picture of what was computed, and the one this package
    has always drawn.
    """
    points = read_points(case)
    faces = read_faces(case)
    owner = read_owner(case)
    used, triangles, cells = {}, [], []
    for name, (_kind, start, count) in read_boundary(case).items():
        if patches is not None and name not in patches:
            continue
        for face_index in range(start, start + count):
            face = [used.setdefault(k, len(used)) for k in faces[face_index]]
            for k in range(1, len(face) - 1):
                triangles.append((face[0], face[k], face[k + 1]))
                cells.append(owner[face_index])
    return [points[k] for k in used], triangles, cells


def cell_centre(case, cell):
    """Where one cell is, in metres: the mean of the centres of its faces, each the mean of its points.

    Near enough OpenFOAM's own cell centre -- which weighs the pyramids each
    face makes with it by their volumes -- to say where on the part a peak is,
    without OpenFOAM to ask.
    """
    points = read_points(case)
    faces = read_faces(case)
    mine = [k for k, owner in enumerate(read_owner(case)) if owner == cell]
    mine += [k for k, neighbour in enumerate(read_neighbour(case)) if neighbour == cell]
    if not mine:
        return None
    centres = [[sum(points[k][axis] for k in faces[f]) / len(faces[f]) for axis in range(3)] for f in mine]
    return [sum(centre[axis] for centre in centres) / len(centres) for axis in range(3)]


# --------------------------------------------------------------------------- #
# What a run leaves                                                           #
# --------------------------------------------------------------------------- #

# What a run keeps, for 'pc cae export -t <type>', as the file type's 'keeps:'
# in 'partcad.yaml' declares it: the case directory, whole -- the dictionaries,
# the mesh OpenFOAM solved on, every time it wrote and each application's log
# -- and the mesh gmsh made, which 'gmshToFoam' read.
CASE = "case"
MSH = "msh"


def keep(request, case, msh, result=None):
    """Keep what this run of OpenFOAM wrote in PartCAD's record of it - and its result - before the case goes.

    'pc cae export -t case' then hands the case directory out as it was left,
    for ParaView, for simpleFoam run again by hand, for a report; '-t msh' the
    mesh gmsh made. Copied out of 'case', which is deleted when the run ends:
    only what the run wrote is kept, and with neither 'case' nor 'msh' none of
    it is. 'result', handed the record, puts what the run worked out into it
    ('record.Result'), which PartCAD colours. The types kept, sorted; none where PartCAD asked for no record - run outside it -
    which a run with a result to hand over refuses, since that record is where
    the result goes.
    """
    kept = support.Record(request)
    if not kept:
        if result is not None:
            raise support.ToolFailed(
                "PartCAD handed this run no record to write its result into: this package needs a PartCAD that "
                "colours a result itself (see 'partcad:' in its partcad.yaml)"
            )
        return []
    if case and os.path.isdir(case):
        kept.keep(CASE, case, name=CASE)
    if msh and os.path.isfile(msh):
        if CASE in kept.kept and _within(msh, case):
            # The case holds it - gmshToFoam reads it there - and is kept whole
            # already: named where the record has it ('case/part.msh'), rather
            # than the same megabytes kept twice.
            kept.keep(MSH, os.path.join(kept.directory, CASE, os.path.relpath(msh, case)))
        else:
            kept.keep(MSH, msh)
    if result is not None:
        result(kept)
    kept.write()
    return sorted(kept.kept)


def _within(path, directory):
    """Whether 'path' is under 'directory' - False where the two are on different drives."""
    path, directory = os.path.abspath(path), os.path.abspath(directory)
    try:
        return path != directory and os.path.commonpath([path, directory]) == directory
    except ValueError:
        return False


def _finite(value):
    """Whether a value of a field - a number, or a vector of them - is finite throughout."""
    if isinstance(value, (tuple, list)):
        return all(math.isfinite(component) for component in value)
    return math.isfinite(value)


def put_field(result, notes, name, per_cell, cells, **said):
    """Put field 'name' into 'result' a value per triangle - its cell's - or leave it out, said in 'notes'.

    'per_cell' is the solver's value in every cell, 'cells' the cell behind
    each triangle ('boundary_surface'). A result is written only of values it
    can be drawn by: where a cell at the boundary holds a value that is not a
    finite number - a run that diverged there - the field is left out and that
    is said, rather than drawn as if it could be trusted. True when it was put.
    """
    behind = sorted(set(cells))
    bad = [cell for cell in behind if not _finite(per_cell[cell])]
    if bad:
        notes.append(
            "'%s' is not a finite number in %d of the %d cells at the boundary, so the result is handed over "
            "without it" % (name, len(bad), len(behind))
        )
        return False
    result.field(name, [per_cell[cell] for cell in cells], location="face", **said)
    return True


# --------------------------------------------------------------------------- #
# Reading a large mesh, over NumPy                                            #
# --------------------------------------------------------------------------- #


def _numbers_of(body, kind=float):
    """Every number of a list's body, brackets and all, as one flat array."""
    import numpy as np

    return np.array(body.replace("(", " ").replace(")", " ").split(), dtype=kind)


def _first_list(text, start=0):
    """'_list_after()' for a list that is the last thing in its file, whose end is not looked for by character."""
    match = re.compile(r"(\d+)\s*\(").search(text, start)
    if not match:
        raise support.ToolFailed("OpenFOAM wrote a list this cannot read")
    return int(match.group(1)), text[match.end() : text.rindex(")")]


def read_numbers(path, width):
    """A file holding one list of vectors, as an array of 'width' numbers each."""
    count, body = _first_list(_content(path))
    return _numbers_of(body).reshape(-1, width)[:count]


def read_labels(path):
    """A file holding one list of indices."""
    count, body = _first_list(_content(path))
    return _numbers_of(body, int)[:count]


def read_faces_flat(case):
    """Every face of the mesh, end to end: (how many corners each has, their point indices)."""
    import numpy as np

    path = os.path.join(case, "constant", "polyMesh", "faces")
    if _class_of(path) == "faceCompactList":
        faces = read_faces(case)
        return np.asarray([len(face) for face in faces]), np.concatenate([np.asarray(face) for face in faces])
    count, body = _first_list(_content(path))
    sizes, corners = [], []
    for size, labels in re.findall(r"(\d+)\s*\(([^)]*)\)", body):
        sizes.append(int(size))
        corners.extend(labels.split())
    return np.asarray(sizes[:count]), np.asarray(corners, dtype=int)


def read_field(case, time, name, count):
    """A field's value in every cell at 'time', as an array."""
    import numpy as np

    path = os.path.join(case, time, name)
    text = _content(path)
    width = 3 if _class_of(path) == "volVectorField" else 1
    uniform = re.search(r"internalField\s+uniform\s+(\([^)]*\)|%s)\s*;" % _NUMBER, text)
    if uniform:
        values = np.tile(_numbers_of(uniform.group(1)), (count, 1))
    else:
        start = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", text)
        if start is None:
            raise support.ToolFailed("OpenFOAM wrote a '%s' this cannot read" % name)
        values = _numbers_of(text[start.end() : text.index(";", start.end())])[: count * width].reshape(-1, width)
    return values if width == 3 else values[:, 0]


def times(case):
    """The times the case has fields of, but for what it started with, in order.

    One that is written with an exponent is refused rather than passed over ('TIMES'): it may well be the last, and what
    came before it would be read in its place.
    """
    odd = [each for each in os.listdir(case) if re.fullmatch(r"\d+(\.\d+)?[eE][+-]?\d+", each)]
    if odd:
        raise support.ToolFailed("OpenFOAM wrote a time as '%s', which is not the iteration it is of" % sorted(odd)[0])
    found = [each for each in os.listdir(case) if re.fullmatch(r"\d+(\.\d+)?", each) and float(each) > 0]
    if not found:
        raise support.ToolFailed("OpenFOAM wrote no result")
    return sorted(found, key=float)
