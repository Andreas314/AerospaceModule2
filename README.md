# Ahmed Body OpenFOAM Workflow

This repository contains OpenFOAM cases for external-flow CFD around a
half-model Ahmed body.  The main case, [`ahmed_update`](ahmed_update), builds
the mesh from the supplied STL, runs a steady incompressible RANS simulation
in parallel, and produces force-coefficient and convergence reports.

`ahmedBody` is an earlier, more manual version of the case retained as a
reference.  Use `ahmed_update` for new simulations.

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

## Repository layout

	ahmed_update/  Primary automated Ahmed-body CFD workflow
		Allrun.pre   Mesh generation, layer design, and mesh validation
		Allrun       Solver execution and convergence analysis
		case.inputs  User-editable flow and mesh inputs
		system/      OpenFOAM mesh, solver, and post-processing dictionaries
		constant/    Physical properties, turbulence model, and Ahmed-body STL

	ahmedBody/     Earlier/reference case with a more manual setup
