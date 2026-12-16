# Glossary

The docs use each of these terms with one meaning only.

## Studies and simulations

```{glossary}
project
  The studies belonging to one paper. `project.yaml` lists the studies and holds the
  analyses that they share, the `stats/` scripts, the figure code, and the
  publishing metadata. Make one with `polyzymd project init`. See
  {doc}`../explanation/projects`.

study
  A set of conditions that you compare with each other, representing part of the space
  of independent variables. All its conditions share one analysis frame, with the
  same atom and residue numbering, reference structures, named regions,
  equilibration window, and control. PolyzyMD compares conditions only within
  one study. Conditions that cannot share one frame, most often because the
  protein differs, go in separate studies. A study folder holds the
  conditions, `study.yaml`, the stored results, and the figures. Make one with
  `polyzymd study init`. See {doc}`../explanation/projects` and
  {doc}`../explanation/study_folders`.

condition
  One point in the space of independent variables, with one value of each
  variable, such as the protein variant, the polymer composition, the
  co-solvent, and the temperature. One `config.yaml`. Its `factors:` name its
  coordinates.

replicate
  One independent simulation of a condition. The replicate number seeds the
  starting structure (the PACKMOL placement of molecules and, with polymers,
  the random draw of each chain's monomer sequence), the initial velocities,
  the thermostat noise, and the barostat moves, on both engines.

simulation folder
  The folder of one condition, `conditions/<name>/` of a {term}`study`, containing its
  `config.yaml` and a `structures/` folder with the inputs.
  `polyzymd study add-condition` makes it.

replicate folder
  The folder of one replicate's output, named by `output.naming_template`
  (for example `trpcage_300K_run1/`). It holds the built system and one
  `production_N/` folder for each production {term}`segment`.

segment
  One part of a production simulation. A long simulation on a cluster runs as
  a chain of SLURM jobs, one segment each. Segment N writes `production_N/`.

run
  One named entry of `analyses:` in `study.yaml`. Its stored results go to
  `results/<run>/`. Two runs can use the same analysis with different
  settings.

result
  One quantity that an analysis reports, such as `mean_rg`. An analysis can
  report several results. `polyzymd analyze --run NAME` selects the result to
  report.

config hash
  The identity of a condition in analysis records and in a study freeze, formed by the
  first 16 hexadecimal characters of the SHA-256 of the config fields that
  decide what was simulated. These fields are the config name, the protein and
  its PDB content, the temperature and pressure, the naming template, the
  small molecule and its SDF content, the polymers, the co-solvents, each
  solute's and the solvent's force-field files and charge source, the water
  model, the ions, the box, and the enabled restraints. Paths and simulation
  phases are not in the hash. It is not the {term}`build config hash`.

build config hash
  The `config_hash` of `build_provenance.json`, the full SHA-256 of every
  field of the config as built. Input files count by their SHA-256. The output
  folders (`projects_directory`, `scratch_directory`) and the minimization
  settings are left out, so a copy of `config.yaml` in another folder has the
  same hash. Any other edit, such as a simulation phase or `openmm.platform`,
  changes it. `run` and `submit` refuse a build whose build config hash no
  longer matches `config.yaml`.
```

## Force fields and system building

```{glossary}
OpenFF
  The Open Force Field toolkit. PolyzyMD uses it to read molecules and to
  assign force-field parameters. See the
  [OpenFF toolkit docs](https://docs.openforcefield.org/projects/toolkit/).

Interchange
  The OpenFF object that holds a parameterized system, including topology, force-field
  parameters, positions, and box. PolyzyMD exports it to OpenMM or GROMACS
  files. See the
  [Interchange docs](https://docs.openforcefield.org/projects/interchange/).

AM1-BCC
  A partial-charge method using a semi-empirical AM1 calculation with bond charge
  corrections. In PolyzyMD it needs AmberTools, which the default
  environments do not include.

NAGL
  The OpenFF graph neural network that predicts AM1-BCC partial charges. It
  does not need a quantum-chemistry program. A component uses it with
  `charges: {method: nagl, model: ...}`.
  See the [NAGL docs](https://docs.openforcefield.org/projects/nagl/).

PACKMOL
  The program that places polymer, co-solvent, and solvent molecules around
  the protein. Its `tolerance` is the smallest distance, in Å, between atoms
  of two different molecules.

PME
  Particle mesh Ewald. A method that computes the long-range electrostatic
  energy in a periodic box.
```

## Statistics

```{glossary}
equilibration window
  The time at the start of each production simulation that an analysis
  discards. Set it with `--eq` or `equilibration:` in `study.yaml`.

statistical inefficiency
  The factor g by which correlation between frames reduces the information in
  a time series. Uncorrelated frames give g = 1.

n_eff
  The effective number of independent samples in a time series, equal to the number
  of frames divided by the {term}`statistical inefficiency` g.

95 % confidence interval
  The interval that PolyzyMD reports for a condition mean. It uses Student's
  t distribution over the replicate means, so n is the number of replicates.

Benjamini-Hochberg
  A correction of p values for many tests. It controls the expected fraction
  of false discoveries among the tests that it reports as significant.
  PolyzyMD applies it within each family of tests and reports `p_adj`.
```
