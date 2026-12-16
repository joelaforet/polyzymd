# Run your first simulation

```{index} !quickstart, !first simulation, !run the example
```

:::{admonition} At a glance
:class: note

- **You will learn:** how a PolyzyMD study is organized (project, study,
  condition) and the loop every study repeats: validate, run, analyze.
- **You need:** PolyzyMD installed, with the clone of the repository. For
  GROMACS, also `gmx`.
- **Time:** about 10 minutes on a laptop CPU, 1 to 2 of them simulating.
:::

In this tutorial you simulate the small protein Trp-cage in water, and then
measure its radius of gyration. The simulation is a few picoseconds long, so
it finishes on a laptop CPU in about two minutes.

## How PolyzyMD organizes your work

PolyzyMD keeps the simulations of one paper in one folder, the
{term}`project`, and nests them in four levels:

- a **project** holds the studies for a paper;
- a **study** holds the conditions that you compare with each other, such as
  one protein with and without a polymer;
- a **condition** is one system that you simulate, written as one
  `config.yaml`;
- a **replicate** is one independent simulation of a condition.

Each level has its own file or folder. After this tutorial, the main parts of
your project look like this:

```text
pz_quickstart/                   # the project
├── project.yaml                 # its studies and the analyses they run
├── trpcage/                     # a study
│   ├── study.yaml               # its conditions, equilibration window, and regions
│   ├── conditions/
│   │   └── water/               # a condition
│   │       ├── config.yaml
│   │       └── structures/trpcage.pdb
│   └── results/                 # the stored analysis results
└── runs/
    └── trpcage/water/
        └── trpcage_300K_run1/   # replicate 1 of the condition: its trajectories
```

You compare conditions within a study, and the replicates of a condition give
the error bars. Git tracks the project, except `runs/`, which holds the
trajectories. {doc}`../explanation/projects` explains why PolyzyMD organizes
data this way.

## What you will do

You learn these steps:

1. Make a project folder with `polyzymd project init`.
2. Add a condition with `polyzymd study add-condition`.
3. Check the config with `polyzymd validate`.
4. Build and run the simulation with `polyzymd run`.
5. Analyze the project with `polyzymd analyze --project`.

## Before you start

:::{admonition} Two folders, one shell
:class: important

- **The clone** of PolyzyMD, here `~/polyzymd`. It holds the environments and
  the example files. You do not work in it.
- **The project folder**, `~/pz_quickstart`. Step 1 makes it, and you run
  every later command from it. The paths in the commands, such as
  `trpcage/conditions/water/config.yaml`, start there.

Install PolyzyMD as {doc}`installation` describes, then open a shell in the
`build` environment from the clone:

```bash
cd ~/polyzymd
pixi shell -e build
```

The shell keeps the environment when you `cd` to another folder, so step 1
can leave the clone. If you cloned PolyzyMD somewhere else, replace
`~/polyzymd` in the commands on this page.
:::

:::{dropdown} Run on the NVIDIA GPU of this machine instead of the CPU

In step 2, after `add-condition`, set
`openmm.platform: CUDA` and `openmm.precision: mixed` in the copied config.
Choose the platform before the first build of a condition. Changing it later
is safe for replicates that have already run, because the platform does not
change the built system. A replicate that is built but has not started must be
built again. In step 4, build in `build` and run in the `sim-cuda-*` environment
that matches your driver (the newest whose CUDA version does not exceed the
`CUDA Version` that `nvidia-smi` prints):

```bash
polyzymd build -c trpcage/conditions/water/config.yaml -r 1    # in the build shell
polyzymd run -c trpcage/conditions/water/config.yaml -r 1      # in a sim-cuda-12-6 shell
```

Open the second shell with `pixi shell -e sim-cuda-12-6` in the clone, after
`pixi install -e sim-cuda-12-6`, and `cd ~/pz_quickstart`. See
{ref}`the local GPU recipe <local-nvidia-gpu>`.
:::

## Step 1: Make the project

Make a project with one study, `trpcage`, outside the clone, and go into it:

```bash
polyzymd project init ~/pz_quickstart --study trpcage
cd ~/pz_quickstart
```

After the PolyzyMD logo, the output is:

```text
created project /home/me/pz_quickstart with studies trpcage

  pz_quickstart/
  ├── project.yaml          the studies, the analyses, and the paper's metadata
  ├── trpcage/
  │   └── study.yaml        its conditions, structures, and regions
  ├── analyses/  stats/  figures/  notebooks/
  └── README.md  LICENSE-code  LICENSE-data

next:
  1. cd /home/me/pz_quickstart
  2. polyzymd study add-condition NAME --new --study trpcage   (or --config FILE, or --from CONDITION)
  3. fill description:, structures:, and regions: in trpcage/study.yaml
  4. list the analyses and fill metadata: in project.yaml
  5. polyzymd project check
```

The command also makes the folder a git repository. This tutorial does the
next steps for you: step 2 adds the condition, and step 5 lists the analysis.

## Step 2: Add the example as a condition

The example folder `examples/quickstart/` holds these files:

| File | What it is |
|---|---|
| `trpcage.pdb` | Trp-cage (PDB 1L2Y, model 1), chain A, with hydrogens, cleaned with `polyzymd clean-pdb` |
| `config.yaml` | The simulation config for OpenMM, on the CPU platform |
| `config_gromacs.yaml` | The same system for GROMACS |
| `README.md` | A short description of the example |

`config.yaml` puts the protein in a rhombic dodecahedron box of TIP3P water
with 0.15 M NaCl, at 300 K and 1 atm. It has one equilibration stage of
0.002 ns (NVT) and a production of 0.004 ns (NPT) that saves 4 frames.

:::{admonition} Use GROMACS?
:class: tip

Add `config_gromacs.yaml` in place of `config.yaml` in the command below,
still as the condition `Water`. It needs `gmx` on `PATH`; PolyzyMD does not
install GROMACS (see {ref}`install-gromacs`). Every step of this tutorial is
then the same, with these differences:

- `validate` prints `Engine: gromacs`.
- The run writes the GROMACS files (`.top`, `.mdp`, `.tpr`, `.xtc`) into the
  replicate folder's `gromacs/` directory. See
  {ref}`Output files <gromacs-output-files>`.
- The run warns that GROMACS doesn't have a Monte Carlo barostat and runs `MC`
  as c-rescale. This is expected. {doc}`../reference/gromacs_openmm` lists what
  each setting becomes in the `.mdp`.

For GROMACS on a cluster, see {doc}`../how_to/run_gromacs`.
:::

Add it to the study as the condition `Water`. Change `~/polyzymd` to the
folder where you cloned the repository:

```bash
polyzymd study add-condition Water --config ~/polyzymd/examples/quickstart/config.yaml --study trpcage
```

The output is:

```
condition Water: /home/me/pz_quickstart/trpcage/conditions/water/config.yaml, listed in study.yaml
warning: the runs go into runs/trpcage/water unless you set scratch_directory in config.yaml; trajectories can use a lot of disk space, so on a cluster set scratch_directory to scratch storage
next: commit, and run polyzymd study check
```

`add-condition` copies the config into `trpcage/conditions/water/` and
`trpcage.pdb` into `trpcage/conditions/water/structures/`, and lists the
condition in `trpcage/study.yaml`.
The copy writes its simulations into the project's `runs/trpcage/water/`
directory.

:::{warning}
The simulations go into the project folder, in `runs/`, unless you set
`scratch_directory` in the config. Trajectories can use a lot of disk space.
On a cluster, set `scratch_directory` to your scratch storage. Git ignores
`runs/`, so the trajectories are not committed.
:::

## Step 3: Validate the config

```bash
polyzymd validate -c trpcage/conditions/water/config.yaml
```

`validate` reads the config and checks every key and value. It does not build
anything. The output is:

```
Validating configuration: trpcage/conditions/water/config.yaml
Configuration is valid!


Summary:
  Name: trpcage_water
  Engine: openmm
  Enzyme: trpcage
  Substrate: None (apo simulation)
  Polymers: Disabled
  Co-solvents: none
  Temperature: 300.0 K
  Pressure: 1.0 atm

Simulation phases:
  Equilibration: 0.002000 ns across 1 stage(s)
    - equil: 300 K, 0.002 ns (NVT)
  Production: 0.004 ns (NPT)
```

## Step 4: Build and run the simulation

```bash
polyzymd run -c trpcage/conditions/water/config.yaml -r 1
```

`-r 1` selects replicate 1. The replicate number seeds the starting structure.
`polyzymd run` does these steps on this machine:

1. It builds the system by solvating the protein with PACKMOL, adding ions,
   and assigning force-field parameters with OpenFF.
2. It minimizes the energy. The protein heavy atoms stay fixed.
3. It runs the equilibration stage.
4. It runs production.

The command prints a log of each step. It takes about one to two minutes on
a laptop CPU. The last lines are:

```
OpenMM simulation completed successfully.
Output directory: /home/me/pz_quickstart/runs/trpcage/water/trpcage_300K_run1
```

The {term}`replicate folder` `trpcage_300K_run1/` now holds the simulation:

```text
runs/trpcage/water/trpcage_300K_run1/
├── build_provenance.json        # the build record: versions, seeds, hashes, physics audit
├── build_provenance.md          # the same record, for people
├── progress.json                # the stages and segments that have run
├── solvated_system.pdb          # the built system, for viewers
├── system.prmtop                # the topology that the analyses read
├── system.xml                   # the OpenMM System
├── minimization/
├── equilibration_0_equil/
└── production_0/
    ├── production_0_trajectory.dcd
    └── ...
```

```{figure} ../_static/renders/quickstart_system.webp
:figclass: pz-render
:class: dark-light
:alt: Trp-cage, a 20-residue protein drawn as a gray cartoon with its side chains, inside a box of water molecules shown as small gray spheres, with a few sodium and chloride ions as larger purple and yellow spheres.

The system you just built (`solvated_system.pdb`): Trp-cage (gray) in its
rhombic dodecahedron of TIP3P water, with Na⁺ (purple) and Cl⁻ (yellow) at
0.15 M plus the ions that neutralize the protein. Water is drawn as its
oxygens; the water in front of the protein is cut away.
```

Open `build_provenance.md`. It records what was built and the result of the
physics audit, which compared every force-field term, charge, and
setting of the built system with the config. It starts like this:

```text
# Build provenance

- engine: openmm
- PolyzyMD <version>; OpenMM <version>
- config hash `c5fb3836...`; 6138 atoms

## Components

| Component | Type | Segment | Molecules | Force field | Charges |
|---|---|---|---|---|---|
| trpcage | protein | PROT | 1 | ff14sb_off_impropers_0.0.4.offxml | library |
| solvent | solvent | SOL | 1941 | openff-2.3.0.offxml | water_model (tip3p) |
| ions | ions | ION | 11 | openff-2.3.0.offxml | library |

## Physics audit: PASSED

25 pass, 2 info
...
| PASS | `nonbonded.settings` | system | nonbonded_method pme, cutoff_nm 0.9, switch_nm 0.8, dispersion_correction True |
...
## Methods to cite
...
```

Below the audit table, `Methods to cite` lists the software, force fields,
and methods of this build, with DOIs, and `Inputs and seeds` lists the box
and the seeds. For what the audit checks and what it does not, see
{doc}`../explanation/physics_audit`.

## Step 5: Measure the radius of gyration

List the analysis in `project.yaml`. Open the file and replace the line
`analyses: {}` with these two lines:

```yaml
analyses:
  rg: {}
```

`rg: {}` runs the radius of gyration with its default settings in every study
of the project. Commit the inputs, so the report can name the commit that made
it:

```bash
git add -A
git commit -m "Add the Water condition and the rg analysis"
```

Then run every analysis of the project:

```bash
polyzymd analyze --project .
```

`analyze` measures the radius of gyration of the protein on each production
frame, and takes the mean of each replicate. The `trpcage` study uses every
production frame, because its `study.yaml` sets `equilibration: 0ns`. A real
study removes the first part of production. The output is:

```
log: /home/me/pz_quickstart/logs/polyzymd-analyze-20261025-215542-pid2435292.log
== study trpcage
== rg
# polyzymd analyze rg  metric mean_rg  unit A  eq 0ns  conditions 1  replicates 1  protocol rg/2
Water  n 1  mean 7.344  sem na  ci95 na  values 7.344  replicates 1  g 1  n_eff 4  eq_detected 0.001 ns
warning: condition Water: replicates 1 have fewer than 20 effective samples, so the start of an equilibrated region cannot be detected reliably; values and statistics are unaffected
warning: condition Water has one replicate, so it has no interval
verdict: Water mean_rg 7.344 A (n 1; no interval below 3 replicates)
```

Read the lines in this order:

1. `verdict:` gives the result, a mean radius of gyration of about 7.3 Å.
   Your value differs a little. The replicate number fixes the starting
   structure and the random seeds, but the CPU threads add up forces in a
   different order on each run, so runs agree statistically, not exactly.
2. The `Water` line gives `n 1`, one replicate. With one replicate there is
   no confidence interval, so `sem` and `ci95` are `na`. The verdict gives an
   interval from three replicates on, as in the next tutorial.
3. The two `warning:` lines come from the short test: one replicate of 4
   frames. A real study has several replicates and many frames.

For the meaning of each field, see {ref}`polyzymd analyze <cli-analyze>`.

PolyzyMD stored the result in `trpcage/results/rg/`:

| Path | Holds |
|---|---|
| `polyzymd_results/` | The value of each frame and a record of what produced it |
| `report.json` | The full report |
| `figures/` | The figures of the analysis |

PolyzyMD writes the figures to files and doesn't open a window. That means
`analyze` doesn't need a display, so it works over SSH, in a batch job, and
under WSL. `--no-plots` skips the figures.

If you run the command again, PolyzyMD reads the stored values and does not
read the trajectory.

## What you did

You made a project, added a condition to its study, validated the config,
simulated a protein in water, and measured one quantity with its provenance.
The steps for a real simulation are the same. Only the protein, the durations,
and the hardware change.

## Next steps

- **What PolyzyMD checked.** The physics audit table in
  `build_provenance.md` compared every term of the build with the force
  fields and charges the config names. {doc}`../explanation/physics_audit`
  explains how, and {ref}`the engine parity check <engine-parity>` compares the energies of
  one build on OpenMM and GROMACS.
- **Your own protein.** Follow {doc}`../tutorials/own_system`. It starts
  from `polyzymd study add-condition --new`, which writes a template config.
- **Your NVIDIA GPU.** Set `openmm.platform: CUDA` before the first run of
  a condition, then build in `build` and run in a `sim-cuda-*` environment.
  See {ref}`the local GPU recipe <local-nvidia-gpu>`.
- **GROMACS.** If `gmx` is installed, add `config_gromacs.yaml` as a
  condition and run it. See {doc}`../how_to/run_gromacs`.
- **A cluster.** Run long simulations on GPUs with `polyzymd submit`. See
  {doc}`../how_to/hpc_slurm` and {doc}`../how_to/monitor_simulations`.
- **More conditions.** Copy a condition with
  `polyzymd study add-condition NAME --from Water`, and change what differs,
  such as a polymer or a co-solvent. See {doc}`../how_to/study_folder`,
  {doc}`../how_to/dynamic_polymers`, and {doc}`../how_to/cosolvents`. For
  shipped configs of these systems, see {ref}`shipped-examples`.
- **More studies.** Add a study for another protein with
  `polyzymd project add-study LABEL`. See {doc}`../how_to/project`.
- **More analyses.** The next lesson, {doc}`../tutorials/first_analysis`,
  runs more replicates and measures their RMSF. See also
  {doc}`../how_to/analysis_chooser`.
