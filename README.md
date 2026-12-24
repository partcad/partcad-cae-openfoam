# partcad-cae-openfoam

Steady, incompressible flow analysis for [PartCAD](https://github.com/partcad/partcad), by
[OpenFOAM](https://www.openfoam.com/). It implements `pc cae cfd`: a flow through a part, laminar, and a flow
[around an object](#around-an-object), averaged over its turbulence.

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

* `<part>.cfd.glb`, the part's boundary coloured by pressure, which the Digital Thread's CFD tab shows;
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

### The pipeline

1. gmsh meshes the part into tetrahedra, each condition's faces a named group and the rest `walls`
   (PartCAD's `cae_support.mesh()`).
2. `gmshToFoam` reads the mesh; the walls are retyped as walls.
3. `polyDualMesh` turns the tetrahedra into their dual polyhedra. A cell-centred solver on raw
   tetrahedra is poor: 13% low on the example pipe's flow rate, against 0.4% on the dual of the same
   mesh.
4. `simpleFoam` marches to a steady state (SIMPLEC, laminar).
5. The result is read back from the case's ASCII files -- no OpenFOAM library in Python.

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

## Around an object

A scenario with `domain: around` asks what a stream does to an object in it: a wind on a chair, a car on a road.
It is asked of a part or of an assembly, by a PartCAD from 0.10.135 on, which puts the object where it stands in its
scene and hands over the stream, the ground and the object's shadow:

```yaml
assemblies:
  chair:
    cfd:
      gale:
        implementation: //pub/feature/cae/openfoam:cfd
        domain: around
        scene: //pub/feature/cae/world:ground-air
        stream: {speed: 20 m/s, yaw: [0, 45, 90]}
        ground: fixed
        validation: min(tipping_margin) >= 1.5
```

It answers with `force` and `moment`, in the scene's frame, and for an assembly with each member's (`bodies`); with
`peak_pressure` and `min_pressure`; and with the pressure on the surface, which PartCAD colours. PartCAD works out the
rest: the coefficients, whether the object tips or slides, and at what speed.

It reads a sweep of the stream (`sweep`), a ground that moves with it (`ground.moving`) and whatever else stands in the
scene (`surroundings`), which is a wall of the flow and is not measured. It does not read a disk pushing the fluid nor a
free surface, and PartCAD refuses it a scenario that has either. A stream with a `pitch` over a ground would go into it,
and is refused here.

### How it is solved

1. The object is turned so that the stream is along X, and written as triangles, a body for each member. A stream from
   another side is the same case with the object turned.
2. `blockMesh` fills a box of the world: five of the object's lengths ahead of it, to its sides and over it, ten behind
   it. `snappyHexMesh` cuts the object out, with cells of `mesh_size` of its length on it, twice that in its wake, and
   its edges kept sharp. An object that fills more than 5 % of the box is refused.
3. `simpleFoam` solves the averaged equations, with k-omega SST and wall functions; laminar where the Reynolds number
   over the reference length is under 2000. The first fifth of the iterations is first order, since a solve begun at
   full accuracy can grow without end.
4. The force is the pressure and the friction on the object's own faces, added up here from the fields. No function
   object is used: Debian's OpenFOAM, which the image has, stops on any with `error in IOstream "sha1"`.
5. What a bluff body leaves behind it seldom stands still. A solve that settles answers with where it settled, and any
   other with the mean over the second half of its iterations. Where that mean still moves, by more than `settled` of
   the stream's pressure on the object's shadow, is a **finding**, which fails the scenario whatever its `validation:`
   says.

`quality` says how good it is: `cells`, `iterations`, `residual`, `blockage`, `y_plus`, and `force_drift`, how far the
mean still moved.

### Measured

Air at 10 m/s round a cube and a plate of one metre, and at 40 m/s round the Ahmed body, on Debian's v1912. The Reynolds
numbers are 0.7 million and 2.8 million.

| | `mesh_size` | Cells | Solver | `cd` | Published |
| --- | --- | --- | --- | --- | --- |
| A cube in free air | 0.05 | 62,000 | 143 s | 1.04 | 1.05 [1] |
| | 0.035 | 86,000 | 259 s | 1.06, did not settle (11 %) | |
| A cube on the ground | 0.05 | 39,000 | 92 s | 1.20 | 1.05 [1] |
| | 0.035 | 63,000 | 179 s | 1.28 | |
| The same, an edge to the stream | 0.05 | 31,000 | 63 s | 0.92 | 0.80 [1] |
| | 0.035 | 47,000 | 147 s | 0.83, did not settle (5.1 %) | |
| A square plate, 50 mm thick | 0.05 | 50,000 | 66 s | 1.22 | 1.17 [1] |
| | 0.035 | 67,000 | 163 s | 1.22 | |
| The Ahmed body, 25° slant | 0.025 | 67,000 | 30 s | 0.41 | 0.285 [2], 0.299 [3] |
| | 0.015 | 243,000 | 154 s | 0.316 | |
| | 0.010 | 743,000 | 1,609 s | 0.280 | |

The solver's time is on one core, and is not all there is: the 243,000 cells took 363 s with their mesh and the reading of
the answer. The last row was stopped by hand at iteration 632, short of the residual the others stopped at, its drag
unmoved to the third figure since iteration 290.

[1] S. F. Hoerner, *Fluid-Dynamic Drag*, 1965, page 3-17, figure 32. The cubes were tested on a wind tunnel's floor, in
whatever boundary layer it had; the ground here is one the stream comes to at full speed.
[2] S. R. Ahmed, G. Ramm, G. Faltin, *Some Salient Features of the Time-Averaged Ground Vehicle Wake*, SAE 840300, 1984,
as COMSOL's *Airflow over an Ahmed Body* tabulates it: 0.285, on stilts, which there are none of here.
[3] W. Meile et al., as N. Ashton et al. tabulate it in *AhmedML*, arXiv 2407.20801, table 1: 0.299, and a lift
coefficient of 0.345.

So: within a few percent for a cube and a plate in free air, a seventh to a fifth over for a cube on the ground, and close
for the Ahmed body on a fine mesh and far out on a coarse one. Something with a rounded nose and a tapered tail asks for a
finer mesh than something the stream lets go of at its corners. Halve `mesh_size` before believing a number, and take a
margin. An averaged solve says nothing of gusts,
nor of the frequency a wake sheds at.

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

Of a flow around an object, whose fluid is its scene's:

| parameter | default | meaning |
| --- | --- | --- |
| `mesh_size` | 0.05 | how big a cell is at the object, as a fraction of the object's largest dimension |
| `iterations_around` | 1000 | iterations it is solved for, unless it settles first |
| `residual` | 1e-6 | initial residual below which it has |
| `settled` | 0.05 | how far the mean force may still move, over the stream's pressure on the object's shadow |
| `turbulence_intensity` | 0.01 | the gusts too small to see that the stream comes in with, over its speed |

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
pytest
```

beside an installed `partcad` (the script imports PartCAD's sandbox helpers; `conftest.py` finds them).
The readers, the face areas and the area-weighted means they make, the case writer, the measurements in
their names and units (and left out when there is nothing to say), every threshold's finding naming its
`limit` and every other naming none, and the messages a machine without OpenFOAM gets are checked
everywhere. Where OpenFOAM, gmsh and build123d are all present, the example pipe is solved and its
measurements compared with Hagen-Poiseuille, and solved again with too few iterations to settle, which has
to be a finding with no `limit`; elsewhere those two are skipped.

`test_around.py` is the same for a flow around an object. Where OpenFOAM is, it solves nine coarse ones in a minute, and
holds them to what is true of any mesh: that the force is the one on the surface that is drawn, that a stream from
another side is the same flow turned, that the members' forces add up, that what stands behind a wall is sheltered.

To keep a case for inspection, set `PARTCAD_OPENFOAM_CASE` to an empty directory before the daemon
starts: the analysis writes its case there instead of into a temporary directory.

## License

Apache License 2.0. OpenFOAM is GPL-3.0 and is not part of this package: the image installs Debian's
build of it, whose sources Debian publishes.
