# Ahmed Body OpenFOAM Workflow

This repository contains OpenFOAM cases for external-flow CFD around a
half-model Ahmed body.  The main case, [`ahmed_update`](ahmed_update), builds
the mesh from the supplied STL, runs a steady incompressible RANS simulation
in parallel, and produces force-coefficient and convergence reports.

`ahmedBody` is an earlier, more manual version of the case retained as a
reference.  Use `ahmed_update` for new simulations.  [`helicopter`](#helicopter-case)
applies the same workflow to a full helicopter.

## Quick start

	cd ahmed_update

	# Inspect the available options
	./Allrun.pre --help

	# Build a medium mesh and run on 8 physical cores
	./Allrun -m M -c 8

`Allrun` generates the mesh when it is missing (or whenever options are
provided), then runs `potentialFoam` and `foamRun -solver incompressibleFluid`.
If the mesh is already present, running `./Allrun` without options reuses it.

The mesh-only step can be run directly:

	./Allrun.pre -m L -c 16

## Configure a case

Edit only [`ahmed_update/case.inputs`](ahmed_update/case.inputs) for normal
case setup:

| Setting | Meaning |
| --- | --- |
| `U` | Inlet velocity in m/s, directed along +x |
| `turbIntensity` | Inlet turbulence intensity |
| `turbLengthScale` | Inlet turbulence length scale in m |
| `yplus` | Target first-cell-centre y+ |
| `nLayersBody`, `nLayersLegs` | Prism-layer counts on the body and legs |
| `meshSize` | Default mesh preset: `S`, `M`, or `L` |

The presets use background cell sizes of 0.16 m (`S`), 0.08 m (`M`), and
0.04 m (`L`), with increasing global-cell limits.  Command-line `-m` and `-c`
options override the default mesh size and core count for a run.

During meshing, the scripts calculate turbulence fields and first-layer
thickness from these inputs, create a half-domain background mesh (symmetry
plane at `y = 0`), and retry `snappyHexMesh` up to three times to achieve at
least 90% layer coverage.

## Outputs

After a successful run, `ahmed_update` contains:

- `grid.FOAM` — reconstructed mesh/case entry point for ParaView
- `postProcessing/forceCoeffs/` — drag, lift, and moment-coefficient data
- `convergence.png` — coefficient histories and residual plot
- `convergence_report.txt` — convergence verdicts, residuals, and y+ summary
- `summary.csv` — one appended row per completed analysis
- `log.*` — logs for meshing, decomposition, solver execution, and analysis

The convergence analysis uses the final 20% of force-coefficient samples and
marks each coefficient converged when both its relative standard deviation and
window-to-window drift are below 1%.

## Visualisation

Open the reconstructed case after meshing or solving:

	paraview grid.FOAM

## Clean generated files

From `ahmed_update`, run:

	./Allclean

This removes generated fields, processor directories, mesh data, post-
processing results, logs, plots, and reports.  It intentionally preserves
`summary.csv`.

## Helicopter case

[`helicopter`](helicopter) is the same idea applied to a full helicopter
(fuselage, rotor, rotor cone, tail, skids) in free flight at constant forward
speed, steady RANS with k-omega SST and wall functions.

The rotor spins through a moving reference frame (MRF): `scripts/mesh.py`
builds a cylindrical `rotorZone` around the rotor (radius 1.05 R, between the
fuselage top and above the blades) with `createZones`, and
`constant/MRFProperties` turns it at `rotorRPM` from `case.inputs`,
counter-clockwise seen from above, ramped up over the first 500 iterations.
`rotorRPM=0` gives a frozen rotor. Only the `rotor` patch uses `MRFnoSlip`
(that condition moves the whole patch); the rotor cone is treated as a fixed
fairing.

The blades in `rotor.stl` have 0 deg pitch, so the rotor gives almost no
thrust: its effect is swirl, blade drag and the power to drive it. At the
334.22 rpm of the original setup the tip speed is 305 m/s (advancing tip Mach
1.0 at 40 m/s), well past what an incompressible solver represents, so treat
the tip region as qualitative.

The two rotor blades are not mirror symmetric about `y = 0`, so the domain is
the full model: inlet, outlet and a free-stream `farField` patch on the four
sides, no ground.

	cd helicopter
	./Allrun -m S -c 10        # mesh + potentialFoam + foamRun + convergence report
	./Allrun.pre -m M          # mesh only
	./Allrun.pre --layers-only # redo only the layers on the last snapped mesh

| File | What to change there |
| --- | --- |
| `case.inputs` | velocity, inlet turbulence, target y+, rotor rpm, layers per part, default mesh size |
| `scripts/mesh.py` (`PARTS`) | STL files, surface refinement levels, which input sets each part's layers |
| `scripts/mesh.py` (top) | mesh sizes, domain size, refinement boxes, coverage target, layer attempts |
| `system/snappyHexMeshDict` | everything else snappy does (snap, quality, default layer controls) |

`scripts/mesh.py` writes `system/meshSettings` (domain, part lists, layer
thickness/expansion per part) which `blockMeshDict`, `snappyHexMeshDict` and
`surfaceFeaturesDict` include, and `constant/caseSettings` (inlet values and
force-coefficient references) used by the fields and `controlDict`.

Meshing runs castellation and snapping once, saves the snapped mesh, then grows
layers with each entry of `ATTEMPTS` in turn until the coverage target (90 % of
the ideal number of layer cells) is reached; the best attempt is kept. The
coverage per part is printed for every attempt.

| Mesh | Background cell | Cells | Layer coverage |
| --- | --- | --- | --- |
| `S` | 2.0 m | 1.95 M | 92.2 % |
| `M` | 1.5 m | 3.84 M | 95.0 % |
| `L` | 1.15 m | 7.52 M | 95.8 % |

Force coefficients use the fuselage length and frontal area as references
(`lRef`, `Aref`), all wall patches together; `postProcessing/forces` has the
per-part forces. Outputs (`convergence.png`, `convergence_report.txt`,
`summary.csv`, `grid.foam`, logs) are the same as for the Ahmed case.

The report also gives rotor thrust, torque and power (from
`postProcessing/rotorForces`, moments about the rotor hub) when the rotor
spins. Results at U = 40 m/s, y+ = 50:

| Mesh | Rotor | Iterations | Cd | Cl | Cm | Rotor power |
| --- | --- | --- | --- | --- | --- | --- |
| `S` | frozen | 2000 | 0.193 | -0.003 | -0.130 | |
| `S` | 334.22 rpm | 1913 | 0.330 | -0.786 | -0.292 | 1.46 MW |
| `M` | 334.22 rpm | 2000 | 0.349 | 1.058 | -0.014 | 1.20 MW |

Both spinning-rotor runs converge (residuals 1e-5 or lower, flat forces), but
to different states: drag and rotor power agree within ~6 % and ~20 %, lift,
pitching moment and rotor thrust (-4.4 kN on S, +8.3 kN on M) do not. A
steady MRF of a two-bladed rotor in forward flight freezes an inherently
periodic flow at one blade position, so that answer is not unique; with
0 deg pitch the thrust is a small difference of large forces. Use the drag;
lift and rotor thrust need a transient sliding-mesh run (and pitched blades
if the rotor is meant to lift). The `L` mesh builds in ~45 min with ~7 GB of
memory; its solve was not run (more than a day on a laptop).

`tail.stl` had a 3 mm hole at the stabiliser tip (now closed); `mesh.py` warns
if any STL is not closed. Inverted cells are rejected during layering
(`minVol` in the relaxed quality controls); `checkMesh` only flags 4-12
skewed faces depending on the mesh size.

## Repository layout

	ahmed_update/  Primary automated Ahmed-body CFD workflow
		Allrun.pre   Mesh generation, layer design, and mesh validation
		Allrun       Solver execution and convergence analysis
		case.inputs  User-editable flow and mesh inputs
		system/      OpenFOAM mesh, solver, and post-processing dictionaries
		constant/    Physical properties, turbulence model, and Ahmed-body STL

	ahmedBody/     Earlier/reference case with a more manual setup

	helicopter/    Full helicopter, free flight, same workflow
		Allrun.pre   Calls scripts/mesh.py
		Allrun       Mesh if needed, solve, convergence report
		scripts/     mesh.py (meshing), stl.py (STL reading), plot_convergence.py
