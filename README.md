# partcad-cae-openfoam

Steady, laminar, incompressible flow analysis for [PartCAD](https://github.com/partcad/partcad), by
[OpenFOAM](https://www.openfoam.com/). It implements `pc cae cfd`.

```shell
pc cae cfd :pipe
pc cae cfd -i //pub/feature/cae/openfoam:cfd :pipe   # this implementation, for one run
pc qual test -f cfd                                 # as a check that fails on any finding
```

## What it computes

The part is read as the **fluid volume**: a duct is analysed by declaring its bore as a part, not the
casting around it. Its `cfd:` section says where the flow goes in and out:

```yaml
sketches:
  bore:
    type: basic
    circle: 5                # the bore, seen end on

interfaces:
  pipe-inlet:
    ports:
      inlet:
        sketch: bore         # the surface this port stands for
  pipe-outlet:
    ports:
      outlet:
        sketch: bore

parts:
  pipe:
    type: build123d
    implements:
      pipe-inlet: [[0, 0, -50], [0, 0, 1], 0]   # Z out of the end face
      pipe-outlet: [[0, 0, 50], [0, 0, 1], 0]
    cfd:
      load:
        pipe-inlet: 0.005 N  # what drives the flow in
      outlet:
        - pipe-outlet        # where it leaves, at the reference pressure
```

* **Inlets** are the ports under `load:`. The force over the area the port's sketch covers is the
  pressure the inlet is held at, above the outlets: 5 mN over a 10 mm bore is 63.66 Pa.
* **Outlets** are the ports under `outlet:`, held at the reference pressure.
* **Every other surface is a wall**, no-slip. `fix:` may name walls too; it changes nothing.

A port is a coordinate frame; its sketch is the surface. PartCAD imprints each sketch on the part before
this package runs and hands it the faces each port covers, so an inlet smaller than the face it sits on
is exactly as large as its sketch. A port with no sketch covers the face it lies on.

What comes back:

* **the result**, as values: the velocity and the pressure on the part's boundary, which PartCAD colours -
  `<part>.cfd.glb`, coloured by pressure, is PartCAD's picture of it, which the Digital Thread's CFD tab
  shows, and `pc cae render` draws any other (see [The result](#the-result));
* **the case**, kept for `pc cae export` (see [What a run keeps](#what-a-run-keeps));
* **measurements**, the numbers a part's `validation:` reads (see [below](#what-cfd-measures));
* a summary line, logged as a note (INFO) rather than a warning -- flow rate, mean outlet speed, peak
  speed, Reynolds number, the pressure each inlet was driven at, cell count, iterations to a steady
  state;
* **findings**, which fail `pc qual test` of a part that states no `validation:`: a flow that did not
  settle, a flow fast enough to be turbulent (Reynolds number past 2300, where this laminar analysis
  stops applying), a speed past `max_velocity`, and a flow rate short of `min_flow_rate` when that is
  set.

### What `cfd` measures

Beside its findings, `cfd` answers with **measurements**: the numbers it arrived at, under the names PartCAD
gives them and in SI, so that a part can state its own limits beside its conditions instead of leaving them to
this package's thresholds:

| Name | Unit | What it is |
| --- | --- | --- |
| `flow_rate` | m^3/s | the volume of fluid leaving through the outlets each second |
| `peak_speed` | m/s | the highest speed of the fluid in any cell |
| `mean_speed` | m/s | `flow_rate` over the outlets' total area |
| `pressure_drop` | Pa | the static pressure on the inlets less that on the outlets |
| `reynolds` | | the Reynolds number at the outlets: laminar below about 2300 |

```yaml
    cfd:
      flowing:
        load:
          pipe-inlet: 0.005 N
        outlet:
          - pipe-outlet
        validation: flow_rate >= 1.5e-6 and peak_speed <= 0.05 and reynolds < 2300
```

How each is had, since a solver's answer can be read several ways:

* `flow_rate` is simpleFoam's own volume flux, `phi`, summed over the faces of every outlet patch. It is
  positive leaving, since a boundary face's normal points out of the fluid.
* `peak_speed` is the largest speed over the **cell centres**, which is where a finite-volume solver has a
  velocity at all.
* `mean_speed` divides by the outlets' area as PartCAD measured it on the part -- the faces each outlet's
  port covers -- rather than by the mesh's patches, which are those faces cut into flat polygons (0.4% short
  of them on the example's bore).
* `pressure_drop` is the area-weighted mean static pressure on the inlet patches less that on the outlet
  patches, multiplied by `density`: simpleFoam's `p` is kinematic, a pressure over the density. With the
  inlets and outlets held at fixed pressures, as this package holds them, it is the pressure the `load:`
  drives the flow with.
* `reynolds` is `density * |mean_speed| * sqrt(4 * outlet area / pi) / viscosity`, across the diameter of a
  circle of the outlets' area -- the bore's own, for a round one. It is the formula PartCAD's other flow
  implementations state it by, so a validation reads the same number from each.

A part that states a `validation:` is judged by it in place of this package's thresholds: each finding they
make names the parameter that decided it, as `limit` (`max_velocity`, `min_flow_rate`), and PartCAD does not
fail a validated part over one. A finding that names none says the numbers cannot be trusted, and fails it all
the same: a flow that did not settle within `iterations`, a flow too fast for a laminar model, a port that
covers no surface of the part, or a surface of the mesh that matches no face of it. The measurements are
reported either way.

### How its numbers are judged

The findings are PartCAD's own verdicts (`cae_support` in PartCAD's wrappers), which every solver package
shares: the flow passes `max_velocity` or falls short of `min_flow_rate`, it did not settle, it is likely
turbulent, a port covers no surface, a surface of the mesh matches no face. Each says what this package always
said, word for word, and carries the numbers that decided it besides (`kind`, `quantity`, `peak`,
`threshold`, `unit`, and for the speed `at`, the centre of the fastest cell in the part's millimetres). One
change is deliberate: a peak speed, a flow rate or a Reynolds number that is not a finite number - a solve that
diverged - is an error of its own, "its answer cannot be judged", where every check used to pass it.

### The result

The analysis draws nothing. What a run worked out goes into PartCAD's record of it as **values** - the
part's boundary surface, in metres, and on it each field with its name, unit and kind, and the limit it was
judged against with the peak it reached - and PartCAD colours it: the model `pc cae cfd` hands back, the IDE's
Analysis tab and a qualification's picture are PartCAD's colouring of the field the result shows by default,
the pressure, and `pc cae render` colours it again for whatever is asked, without running OpenFOAM again:

```shell
pc cae render --cfd -t png :pipe                                  # the pressure, with its colour bar in Pa
pc cae render --cfd -t png --field velocity :pipe                 # the speed, in m/s
pc cae render --cfd -t png --field velocity --range allowable :pipe   # red at max_velocity
pc cae export --cfd -t vtu :pipe                                  # both fields, for ParaView
```

| Field | Unit | Kind | What it is |
| --- | --- | --- | --- |
| `pressure` | Pa | scalar, per face | the static pressure relative to the outlets, which are held at nought: simpleFoam's kinematic `p` times `density`; what a picture shows unless asked otherwise |
| `velocity` | m/s | vector, per face | the flow's velocity, a picture showing its magnitude |

OpenFOAM has a value in every cell and none at a point, so both are handed over **per face**: one value per
triangle of the boundary surface, the value of the cell behind it - the picture this package always drew -
rather than made up at the points. They are values of the cells next to the boundary, so a wall shows the
speed of the fluid beside it rather than the nought of no-slip. There is no volume in the result: OpenFOAM's
cells are polyhedra, which a result holds no shape for, so a section cuts the surface alone. `vtu` is not a
file OpenFOAM keeps: PartCAD writes it from the result, the surface with both fields as cell data.

Its one limit is `max_velocity`, against the peak speed - over every cell, inside the part as well as at its
boundary, so it can be higher than the fastest face a picture shows - and where that fastest cell is. The flow
rate's floor and the Reynolds number's bound are judged too, and said in the findings and the measurements,
but are no limit of the result: neither is a field of it. A field with a value that is not a finite number in
a cell at the boundary - a run that diverged there - is left out of the result, and said in the run's notes.
There is no `scale_to_allowable`: this package never took one, and the FEA packages that did no longer do -
the range a picture is drawn over is the picture's (`--range allowable`), not part of the key of a run.

### What a run keeps

A run also keeps what OpenFOAM read and wrote, for the next tool - ParaView, simpleFoam run again by hand, a
report - in PartCAD's record of the run, rather than deleting it with its temporary directory. Each is handed
out exactly as the run left it:

```shell
pc cae export --cfd -t case :pipe          # pipe.cfd.case/: the whole case
pc cae export --cfd -t msh -O out :pipe    # out/pipe.cfd.msh: the mesh gmsh made
```

| type | what it is |
| --- | --- |
| `case` | the OpenFOAM case simpleFoam solved, a directory, whole: `system/` and `constant/` with the polyhedral mesh, `0/` and the time it settled at, and `log.gmshToFoam`, `log.polyDualMesh`, `log.simpleFoam` |
| `msh` | the tetrahedral mesh gmsh made of the part, each condition's surfaces a named group, as gmshToFoam read it - the case's own `part.msh`, which the record holds once |

The file type declares both under `keeps:` in `partcad.yaml`, so a type it does not keep is refused before
anything runs, naming the ones it does. A record is cached with the run, so exporting a kept type of a run
that has not changed runs nothing; so does `-t vtu`. It takes a PartCAD whose sandbox has the record writer,
the result record and the shared verdicts: this package's `partcad:` floor, the release PartCAD's change is
merged as. A run with a result to hand over and no record to write it into - a PartCAD older than that - fails,
saying so.

Every file is kept as it was written. The logs say where the run was: each names the case's directory (the
run's temporary one), the machine (in an image, the container's name), the process id and when it ran, and
OpenFOAM's build. The dictionaries this package wrote name nothing of the machine: the mesh is read from the
case itself.

### The pipeline

1. gmsh meshes the part into tetrahedra, each condition's faces a named group and the rest `walls`
   (PartCAD's `cae_support.mesh()`).
2. `gmshToFoam` reads the mesh; the walls are retyped as walls.
3. `polyDualMesh` turns the tetrahedra into their dual polyhedra. A cell-centred solver on raw
   tetrahedra is poor: 13% low on the example pipe's flow rate, against 0.4% on the dual of the same
   mesh.
4. `simpleFoam` marches to a steady state (SIMPLEC, laminar).
5. The result is read back from the case's ASCII files -- no OpenFOAM library in Python -- and handed
   to PartCAD as values in the run's record, with the case and the mesh kept beside it, before the
   case's temporary directory goes.

### Measured

`examples/feature_cae` in the PartCAD repository has a pipe whose answer is a formula. Through
`pc cae cfd :pipe`:

| | Hagen-Poiseuille | this package |
| --- | --- | --- |
| Flow rate | 1.5625 mL/s | 1.556 mL/s (-0.4%) |
| Centreline (peak) speed | 0.03979 m/s | 0.0398 m/s |
| Reynolds number | 1.79 | 1.78 |

The same numbers from the image (Debian's OpenFOAM v1912, 14,643 cells, 19 s) and from a workstation's
conda-forge OpenFOAM v2412 (14,704 cells).

## Parameters

Set in a `cae: cfd:` section of the package that uses this one, or of the part:

| parameter | default | meaning |
| --- | --- | --- |
| `mesh_size` | 0.05 | largest tetrahedron, as a fraction of the part's largest dimension |
| `density` | 1.204 | kg/m^3 (air) |
| `viscosity` | 1.82e-5 | dynamic viscosity, Pa*s (air) |
| `iterations` | 2000 | SIMPLE steps allowed to reach a steady state |
| `residual` | 1e-6 | initial residual below which it counts as steady |
| `poly_dual` | true | solve on the dual polyhedra of gmsh's tetrahedra |
| `feature_angle` | 70 | degrees past which an edge stays sharp in the dual |
| `max_velocity` | 50 | m/s; a faster flow is a finding |
| `min_flow_rate` | unset | m^3/s; a smaller flow is a finding |

## What it needs

**A container runtime, or OpenFOAM installed.**

With a container runtime PartCAD runs the analysis in the image `partcad.yaml` names: PartCAD's Python
base image plus Debian's `openfoam` and `python3-gmsh`, for amd64 and arm64. Nothing to install.

Without one, PartCAD runs it in a conda or venv sandbox on the host, and OpenFOAM has to be there. It is
found by its `etc/bashrc`, in this order:

1. `PARTCAD_OPENFOAM_BASHRC`, naming the file;
2. the shell PartCAD's daemon was started from, if it has sourced one already (`WM_PROJECT_DIR` set and
   `simpleFoam` on `PATH`);
3. an OpenFOAM installed into the sandbox's own conda environment;
4. `/usr/share/openfoam/etc/bashrc` (Debian, Ubuntu), `/usr/lib/openfoam/openfoam*/etc/bashrc`
   (OpenCFD's packages), `/opt/openfoam*/`, `~/openfoam/openfoam*/`, `~/OpenFOAM/OpenFOAM-*/`.

The daemon is what runs the analysis, so a variable set in your shell reaches it only when the daemon is
started from that shell: `pc daemon stop` first.

**Which OpenFOAM.** The OpenCFD lineage (openfoam.com, `v2412` and the like) -- the one Debian,
conda-forge and the `opencfd/*` images ship. The openfoam.org lineage replaced `simpleFoam` with
`foamRun` modules in version 11 and is not supported; finding only that one is reported as such.

gmsh comes from pip everywhere pip has a wheel, which is everywhere except 64-bit ARM Linux. There, use
the image, or install `python3-gmsh` or conda-forge's `gmsh` and make it visible to the sandbox.

### The pin

`dockerImage:` names the image by a hash of what it is built from -- the Dockerfile, `verify_image.py`
and the Python version -- not by a version. Run `./image-tag.sh` after changing any of them and update the
pin; the `Image` workflow refuses to build if the two disagree, and publishes `<tag>-amd64` and
`<tag>-arm64` on a push to `main`.

## Tests

```shell
pytest                                        # beside an installed partcad
PARTCAD_WRAPPERS=../partcad/src/partcad/wrappers pytest   # or a checkout's wrappers
```

The script imports PartCAD's sandbox helpers - `cae_support`, its record writer and, for the tests, the
result reader `cae_result` - which `conftest.py` finds in `$PARTCAD_WRAPPERS` or in the `partcad` installed
beside the tests. A test that needs PartCAD's result record is marked `record`, and skips with one reason on a
PartCAD without it; the run ends saying how many ran against it. CI runs the suite (`.github/workflows/test.yml`)
in this package's image, against PartCAD's `devel` wrappers, so that nothing in it is skipped there -- with
`PC_REQUIRE_SOLVER=1`, which fails an end-to-end test that would skip for want of OpenFOAM, gmsh or build123d --
and fails if the PartCAD it read has the record and none ran.

The readers (a diverged value read as one, keeping its place), the face areas and the area-weighted means they
make, the case writer, the measurements in their names and units (and left out when there is nothing to say),
every finding in the words this package always used, every threshold's finding naming its `limit` and every
other naming none, a peak that is not a number refused, and the messages a machine without OpenFOAM gets are
checked everywhere. So is the result, from a canned case - two cells, their velocity and kinematic pressure as
simpleFoam writes them, run through `process()` itself, so that the pressure handed over is this package's own
kinematic `p` times the density - kept and handed over with PartCAD's own record writer and read back with PartCAD's
reader: the case kept whole and the mesh once, each field per face in its unit, the limit with its peak and
where it is, the default, a field that is not finite left out and said, and a run with no record refused.
Where OpenFOAM, gmsh and build123d are all present, the example pipe is solved and its measurements compared
with Hagen-Poiseuille, its record and result checked, and solved again with too few iterations to settle,
which has to be a finding with no `limit`; elsewhere those two are skipped.

Every run keeps its case in its record (see [What a run keeps](#what-a-run-keeps)). To keep one outside
PartCAD as well, set `PARTCAD_OPENFOAM_CASE` to an empty directory before the daemon starts: the analysis
writes its case there instead of into a temporary directory.

## License

Apache License 2.0. OpenFOAM is GPL-3.0 and is not part of this package: the image installs Debian's
build of it, whose sources Debian publishes.
