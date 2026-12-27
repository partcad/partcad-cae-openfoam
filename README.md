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
  Under `flow:` instead (`pipe-inlet: 1.5 ml/s`), or `speed:` (`0.02 m/s`), an inlet is let so much in and
  the pressure that takes is what `pressure_drop` answers. The flow comes in as out of a
  long duct with the inlet's cross-section, in a round one as a parabola: what a sharp entry costs is not in it. In the pipe above
  `peak_speed` and the pressure are within 2 % of the exact ones, on cells of 0.8 mm and of 2.
* **Outlets** are the ports under `outlet:`, held at the reference pressure.
* **`domain: inside`** is the same question of what a part or an assembly encloses: a manifold of a body and its fittings.
  PartCAD hands over the solid of its cavity, closed at the ports' sketches, so nothing below is different.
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

That is of a flow through a part. Of one around an object the record holds the result and neither of these: gmsh makes no
mesh of it, and its case is gigabytes for every side the stream is asked from. An export of one says that the run wrote
none. `PARTCAD_OPENFOAM_CASE` keeps that case where you say (see [Tests](#tests)).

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

## Around an object

A scenario with `domain: around` asks what a stream does to an object in it: a wind on a chair, a car on a road.
It is asked of a part or of an assembly, by a PartCAD that has scenarios (partcad/partcad#1107), which puts the object where it stands in its
scene and hands over the stream, the ground and the object's shadow:

```yaml
assemblies:
  chair:
    cfd:
      gale:
        implementation: //pub/feature/cae/openfoam:cfd
        domain: around
        scene: //builtin/scene:ground-air
        stream: {speed: 20 m/s, yaw: [0, 45, 90]}
        ground: fixed
        validation: min(tipping_margin) >= 1.5
```

It answers with `force` and `moment`, in the scene's frame, and for an assembly with each member's (`bodies`); with
`peak_pressure` and `min_pressure`; and with the pressure on the surface, which PartCAD colours. PartCAD works out the
rest: the coefficients, whether the object tips or slides, and at what speed.

It reads a sweep of the stream (`sweep`), a ground that moves with it (`ground.moving`), a wind that is slower near the
ground (`profile`), rotors that push the fluid (`disk`) and whatever else stands in the scene (`surroundings`), which is a
wall of the flow and is not measured. It does not read a free surface, and PartCAD refuses it a scenario that has one. A
stream with a `pitch` over a ground would go into it, and is refused here.

### How it is solved

1. The object is turned so that the stream is along X, and written as triangles, a body for each member. A stream from
   another side is the same case with the object turned, on the same cells.
2. `blockMesh` fills a box of the world: five sizes ahead of what stands in it, to its sides and over it, and ten behind
   it, a size being the largest dimension of **everything** in the scene. `snappyHexMesh` cuts the object out. The world's
   cells are 0.4 of a size, and are halved until they are no bigger than `mesh_size` of the object's own largest
   dimension at the object, and twice that in its wake. So `mesh_size` is a bound and `cell_size` what it came to: 0.035
   gives the cells of 0.025. Three thinner layers lie on the object's surface, and its edges are kept sharp.
3. A member that is thin, and the narrowest gap there is, are given finer cells of their own: `cells_across` of them
   across it, over `thin_levels` more halvings at most. The gap may be over the ground, between two members, within one, or
   to what stands beside the object; the cells in it are laid along the object's side of it, as deep as it is wide, and
   what stands beside keeps its own everywhere else. What is thin is what the stream meets: a tube with both
   ends closed is as thick as it is wide, and the hollow in it is no part of the mesh.
4. `simpleFoam` solves the averaged equations, with k-omega SST and wall functions; laminar where the Reynolds number
   over the reference length is under 2000. The first fifth of the iterations is first order, since a solve begun at
   full accuracy can grow without end.
5. The force is the pressure and the friction on the object's own faces, added up here from the fields. No function
   object is used: Debian's OpenFOAM, which the image has, stops on any with `error in IOstream "sha1"`. It is looked at
   forty times over the iterations, and so are its moment and, of an assembly, the force and the moment on each member. When
   every one of them has stayed within half a percent for eight looks the flow stands still, and that is the answer; of any
   other the mean over the second half of the iterations is.

A member wholly inside others is in no stream: it bears nothing, and a note says so. Where two members meet there is an
edge that is neither's: its places are kept on both, but it is not drawn as a line first, as an object's own edges are. It
is a corner that holds the stream and not one that lets it go.

### What is not in the stream

**Unless the scene says otherwise, it comes in at one speed at every height, and as smooth as a tunnel's**
(`turbulence_intensity: 0.01`). The ground under it has the world's own coarse cells until the object is near, so no
boundary layer grows on it. To what stands on it, it is nearly a mirror: a cube on the ground is pushed like the half of a
prism twice as tall, at the stream's full speed down to its foot. A tunnel's floor, or a field, has slower air there.

**Gusts are not in it**, whatever a scenario calls its stream.

### A wind that is slower near the ground

A scene whose medium has a `profile` says by which law it is: over a roughness length, or by a power of the height (see
"A wind is slower near the ground" in PartCAD's chapter on scenes). It comes in by that law, with the turbulence that such
a wind has where nothing but the ground makes any: `k = u*^2 / sqrt(0.09)` at every height and `omega = u* / (0.41
sqrt(0.09) (z + z0))` [6], in place of `turbulence_intensity`. The floor is as rough as the law's, or the wind would change
its shape on the way: `nutkRoughWallFunction`, which is the law `ln(z / z0)` itself where the size of its sand grains times
its constant is `9.8 z0`. (The grains are its formula's and no thing on the ground; what goes wrong where the two are taken
for each other is [7].) A power law says no roughness and is given the one whose logarithm has its slope at `height`,
`z0 = height exp(-1 / exponent)`.

How much of it is left where the object is, in a box with nothing in it, 48 m long and 18 m high on cells of 0.6 m, at
28.4 m/s 10 m over the ground, 16 m from where it comes in:

| Ground | Height | By the law | There | Its `k`, by the law and there |
| --- | --- | --- | --- | --- |
| roughness 50 mm | 0.3 m | 10.42 m/s | 9.77 m/s | 16.1, 16.9 m²/s² |
| | 1.5 m | 18.39 | 18.50 | 16.5 |
| | 5.1 m | 24.82 | 24.96 | 16.1 |
| | 9.9 m | 28.35 | 28.48 | 16.0 |
| exponent 0.154 | 0.3 m | 16.55 | 14.28 | 10.7, 12.6 |
| | 1.5 m | 21.20 | 21.36 | 9.5 |
| | 5.1 m | 25.60 | 25.82 | 10.3 |
| | 9.9 m | 28.36 | 28.52 | 10.7 |

So over the lowest cell it is within 1.5 % of what was asked for. Over ground of 300 mm the same cells stand no higher than
the roughness length, and the lowest of them has no wind in it at all: that is a finding, and an object there wants the
hedges and the houses that make such a ground rough in its scene. It is the mean wind of a level country, with no gusts in
it: EN 1991-1-4 takes a structure lower than its `z_min`, which is 2 m over grass, at the wind of that height, and the
turbulence besides.

**Under the profile's `minimum` it is no slower than there** - 2 m over grass, which is EN 1991-1-4's `z_min`, unless the scene
says otherwise. That is a code's wind for what is low, and none that a ground makes: on the rough floor it had lost half of its speed
in the lowest cell by the time it was at the object. So the floor under such a wind is a smooth one. In the same box, 16 m
from where it comes in, over what was asked for:

| Height | 0.3 m | 0.9 | 1.5 | 2.1 | 2.7 | 3.9 | 5.1 | 9.9 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| on the rough floor | 0.51 | 0.89 | 1.04 | 1.10 | 1.07 | 1.04 | 1.03 | 1.01 |
| on a smooth one, which is what is done | 0.96 | 1.01 | 1.05 | 1.07 | 1.04 | 1.01 | 1.00 | 1.00 |

So it is a few percent more than asked for about the height it is held under, and 4 % less in the cell on the ground.

On an object, with `minimum: 0`: a cube of a metre standing on that ground of 50 mm, in 28.4 m/s 10 m over it, on 46,132 cells of 50 mm. In
the even wind it is pushed with 636 N, and in the slower one with 130 N, 0.20 of it, where the mean of the wind's pressure
over the cube's height is 0.19 of the even one's. Neither answer is one to use: both runs say that their cells are too thick
at the wall, and the even one that its force had not settled. It is the share that was looked at.

### A rotor in the stream

`disk: {rotor: 3 N}` is a rotor without its blades: a force on the fluid, along the axis of the port it is on, spread
evenly over the circle that port's sketch draws and over three cells of depth. What the fluid makes of it is solved for,
and the answer has, beside the force on the object, `induced_speed` - how much faster than the stream the fluid goes
through the circle - `ideal_power`, the thrust times the speed it goes through with, and `disk_loading`.

`stream: {speed: 0}` is a hover. The box is then open on every side, and the rotors draw in what they push.

**The thrust is not in the force that comes back.** That is what the fluid does to the object's surface: under a rotor, a
downwash on the arm that holds it, which the thrust has to lift besides the weight. There are no blades in it, no swirl
behind them, and no gusts of a blade going by.

One rotor of 254 mm pushing 3 N down, over a post 40 mm across, on Debian's v1912 with `mesh_study: false`:

| | By its momentum | Solved |
| --- | --- | --- |
| a hover, 12.7 mm cells on the post | 4.92 m/s through it | 4.88 m/s, and 0.123 N down on the post |
| the same, 6.35 mm cells | 4.92 m/s | 4.88 m/s, and 0.105 N |
| 9.83 m/s across it | 2.39 m/s more than the stream | 2.31 m/s |

The left column is `sqrt(T / (2 rho A))`, and Glauert's for a rotor going forward, which is a supposition of his and no
law. In both the rotor is by itself, and the post is not in it.

### What says an answer cannot be trusted

A finding, with no `limit`: it fails the scenario whatever its `validation:` says.

| It is said when | |
| --- | --- |
| the force or the moment has not settled | its mean over the second half of the iterations moved by more than `settled` of itself, or it swung by more than twice that about its mean. A force that is less than 2 % of what the stream presses on the object's shadow with is held against that 2 % instead, and a moment against as much at the end of an arm as long as the object |
| the equations are not solved | the pressure's residual is over `settled_residual` |
| the mesh is too coarse for the object | fewer than `cells_across` cells across its thinnest member or its narrowest gap |
| the mesh is too coarse at the wall | on more than `wall_share` of the surface the first cell is past where a wall function is one: 300 wall units, or a fifth of a boundary layer |
| the ground is rougher than its cells | a `profile` whose roughness length is no less than how high the lowest cells on the ground stand |
| the answer is the mesh's | a mesh twice as coarse gives a force more than `mesh_sensitivity` away |
| the fluid is squeezed | a gas past 0.3 of the speed of sound in it, where it goes fastest: with a `profile`, at the top of what stands in it |

What fills more than 5 % of the box is refused.

**What a member bears is held to the same, and only warned of.** A member's load is settled to within `settled` of itself, or
of a tenth of what the whole object bears, whichever is more. One that is not is named in a warning, with how far off it is,
and the scenario stands or falls by what is said of the whole object: a chair does not go over because the wind behind one
of its legs comes and goes. The member says it as well, where its load is read: `bodies["leg"]["unsettled"]` is
`{"force": 0.14}`, the larger of how far that moved and how far it swung, and is not there where all of it settled.
Look there before a stress analysis is given that load with `from:`.

`quality` has the numbers behind them: `cells`, `cell_size` (mm, at the object), `iterations`, `residual`, `blockage` (%),
`force_drift` and `force_swing` (of the force), `y_plus`, `beyond_wall_function` (%) and `mesh_sensitivity` (%).

**None of them says that an answer is right**, and `mesh_study` is the one that says most. The coarser mesh takes a part
of the time the other does, so it is on unless a scenario says `mesh_study: false`: the Ahmed body below comes to 0.49 on
the default mesh, two thirds over what was measured, and nothing else about that run is out of order.

### Measured

Air at 10 m/s round a cube and a plate of one metre, and at 40 m/s round the Ahmed body, on Debian's v1912, each solved
once per row with `mesh_study: false`. The Reynolds numbers are 0.7 million and 2.8 million. **Every row that was run is
here**, and a row in italics is one whose own findings say not to trust it.

| | `mesh_size` | Cells | `cd` | What it said of itself | Published |
| --- | --- | --- | --- | --- | --- |
| A cube on the ground, a face to the stream | *0.1* | *22,000* | *1.20* | *swings by 14 %, equations not solved, coarse at the wall* | 1.05 [1] |
| | *0.05* | *47,000* | *1.28* | *swings by 51 %, equations not solved* | |
| | *0.025* | *177,000* | *1.21* | *swings by 28 %, its mean still moved by 6 %* | |
| The same, an edge to the stream | *0.05* | *51,000* | *0.90* | *equations not solved (0.021)* | 0.80 [1] |
| | *0.025* | *208,000* | *0.92* | *equations not solved (0.012)* | |
| A cube in free air | *0.1* | *38,000* | *1.11* | *coarse at the wall* | about 1.15 [2] |
| | 0.05 | 71,000 | 1.09 | | |
| | 0.025 | 243,000 | 1.07 | | |
| A square plate, 50 mm thick, in free air | 0.05 | 154,000 | 1.22 | | 1.17 [1], 1.14 [3], 1.07 [3] |
| | 0.025 | 258,000 | 1.22 | | |
| The Ahmed body, 25° slant, on the ground | 0.05 | 44,000 | 0.49 | | 0.285 [4], 0.299 [5] |
| | 0.025 | 91,000 | 0.35 | | |
| | 0.0125 | 405,000 | 0.294 | | |

[1] S. F. Hoerner, *Fluid-Dynamic Drag*, 1965, page 3-17, figures 32 and 33. The cubes were tested on a wind tunnel's
floor.
[2] D. I. Greenwell, *Modelling of Static Aerodynamics of Helicopter Underslung Loads*, ICAS 2008, figure 2, whose curve
is ESDU 71016's: read off the plot.
[3] X. Ortiz, D. Rival, D. Wood, Energies 2015, 8, 2438: ESDU 70015's formula, and their own measurement.
[4] S. R. Ahmed, G. Ramm, G. Faltin, *Some Salient Features of the Time-Averaged Ground Vehicle Wake*, SAE 840300, 1984,
as COMSOL's *Airflow over an Ahmed Body* tabulates it: 0.285, on stilts, which there are none of here.
[5] W. Meile et al., as N. Ashton et al. tabulate it in *AhmedML*, arXiv 2407.20801, table 1: 0.299, and a lift
coefficient of 0.345, where the finest mesh here gives 0.26.
[6] P. J. Richards, R. P. Hoxey, *Appropriate boundary conditions for computational wind engineering models using the k-ε
turbulence model*, Computational Wind Engineering 1, 1993, 145-153, with `omega` for its `epsilon`: `epsilon / (0.09 k)`.
[7] B. Blocken, T. Stathopoulos, J. Carmeliet, *CFD simulation of the atmospheric boundary layer: wall function problems*,
Atmospheric Environment 41, 2007, 238-252.

What that shows, and what it does not:

- **A cube on the ground is pushed too hard, by 15 to 22 %, and never settles.** The stream comes at it at full speed down
  to its foot, off a floor with no boundary layer on it, which the tunnel's had (see "What is not in the stream"). Its wake
  swings from side to side, which an averaged solve can only follow. None of the five runs is one to rely on, and each
  says so.
- **In free air the cube is 5 to 7 % under a curve read off a plot**, and the plate 4 % over what was measured. Neither moves
  by more than 2 % between its two meshes.
- **The Ahmed body has not stopped moving.** 0.294 is between the two published numbers, and that is no proof: it is 28 %
  and then 16 % less with each halving of the mesh, and nothing here says where that ends. No row says so of itself, for each
  is one mesh. With `mesh_study`, which is on unless it is switched off, all three are findings.

So sharp-edged things in free air are answered to within several percent on the default mesh. Something the stream follows
round a curve and lets go of on a slope is not, on any mesh here. For what stands on the ground, take a margin of a
quarter. An averaged solve says nothing of gusts, nor of the frequency a wake sheds at.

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
| `mesh_size` | 0.05 | how big a cell may be at the object, as a fraction of the object's largest dimension |
| `cells_across` | 3 | how many cells there have to be across what is thin or narrow |
| `thin_levels` | 2 | how many times more its cells may be halved for that |
| `wall_share` | 0.25 | how much of the surface may have its first cell past where a wall function is one |
| `mesh_study` | true | solve on a mesh twice as coarse as well, and say how far the force moved |
| `mesh_sensitivity` | 0.10 | how far it may, over the force |
| `iterations_around` | 1000 | iterations it is solved for, unless every load of it stands still first |
| `residual` | 1e-6 | initial residual below which it has. One over 1e-5 is taken as that: loads were seen to stand still there, and not at a looser one, where it is the loads that say when it stands still |
| `settled` | 0.05 | how far the mean of the force and of the moment may still move, over itself; it may swing by twice that. What a member bears is warned of past it |
| `settled_residual` | 0.01 | what the pressure's residual has to be under, where it has not settled |
| `turbulence_intensity` | 0.01 | the gusts too small to see that the stream comes in with, over its speed; more than nought |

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

**Which PartCAD.** The one `partcad:` in `partcad.yaml` asks for, for a flow through a part: it passes over the names under
`reads:` and the parameters it has no use for. A flow around an object needs a PartCAD that has a scenario to state one
with (partcad/partcad#1107); one before it refuses the scenario's `domain:` as a key it does not take, and asks this
package nothing.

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

`test_around.py` is the same for a flow around an object: how big the box is, how fine its cells are, what is thin, narrow
or hidden, and each finding above are checked by hand. Where OpenFOAM is, it solves a dozen coarse flows in some minutes,
and holds them to what is true of any mesh: that the force is the one on the surface that is drawn, that a stream from
another side is the same flow turned, that the members' forces add up, that what stands behind a wall is sheltered.

Every run through a part keeps its case in its record (see [What a run keeps](#what-a-run-keeps)). To keep one outside
PartCAD as well, or that of a flow around an object, which no record has, set `PARTCAD_OPENFOAM_CASE` to a directory before
the daemon starts: each analysis writes its case into a directory of its own there, instead of into a temporary one.

## License

Apache License 2.0. OpenFOAM is GPL-3.0 and is not part of this package: the image installs Debian's
build of it, whose sources Debian publishes.
