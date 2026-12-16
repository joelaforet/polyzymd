# Which analysis should I run?

You already have trajectories. This page helps you choose the analyses that match the question you want to answer.
To read the trajectories with your own MDAnalysis or `gmx` tools instead,
see {doc}`own_analysis`.

:::{admonition} Environment setup
:class: tip

All analysis commands below assume you have activated the PolyzyMD analysis
pixi environment:

```bash
pixi shell -e analysis
```

Alternatively, prefix each command with `pixi run -e analysis`.
The `build` environment holds the same analysis tools, so `pixi shell -e build`
works too. The quickstart uses it.
:::

## Quick recommendation

If you are new to PolyzyMD or doing routine characterization, start with:

- `rmsd`, overall structural stability over time
- `rmsf`, per-residue flexibility
- `contacts`, polymer-protein interactions (if polymer is present)
- `secondary_structure`, fold integrity

This set gives a useful first pass before you move to more specialized analyses.

## Question-to-analysis chooser

| Question | Recommended analyses |
|----------|---------------------|
| Is my protein stable? | `rmsd`, `rmsf`, `secondary_structure` |
| Does the polymer interact with the protein? | `contacts`, `hydrogen_bonds` |
| Which residues interact with the polymer? | `contacts`, `hydrogen_bonds` |
| Is the active site accessible? | `sasa`, `distances` |
| Does the polymer shield the protein surface? | `sasa` |
| Are catalytic residues properly positioned? | `distances`, and the catalytic triad routine ({doc}`analysis_triad_quickstart`) |
| Is a specific atom-pair distance maintained? | `distances` |
| Are specific hydrogen bonds formed, such as those of a catalytic triad? | the catalytic triad routine ({doc}`analysis_triad_quickstart`) |
| How compact is the protein? | `rg` |

## Analysis quick reference

| Analysis | Runs through | Cost | Input needed |
|----------|--------------|------|--------------|
| `rmsd` | `polyzymd analyze rmsd` | Low | Atom selection |
| `rg` | `polyzymd analyze rg` | Low | Atom selection |
| `rmsf` | `polyzymd analyze rmsf` | Low | Atom selection |
| `secondary_structure` | `polyzymd analyze secondary_structure` | Low | (uses protein by default) |
| `contacts` | `polyzymd analyze contacts` | High (SASA with and without the polymer on every frame); lower with `--set method=distance` | Polymer + protein selections |
| `distances` | `polyzymd analyze distances` | Low | Atom pairs |
| `sasa` | `polyzymd analyze sasa` | High | Target + context selections |
| `hydrogen_bonds` | `polyzymd analyze hydrogen_bonds` | High (MDAnalysis `HydrogenBondAnalysis` on every frame) | Groups + summaries |
| catalytic triad | a routine on the analysis API, {doc}`analysis_triad_quickstart` | Low | The triad's donor and acceptor atoms |

## Run several analyses

`polyzymd analyze` runs one analysis over every condition given with `-c`, so
run it once per analysis:

```bash
polyzymd analyze rmsf -c A/config.yaml -c B/config.yaml --eq 10ns
polyzymd analyze contacts -c A/config.yaml -c B/config.yaml --eq 10ns
polyzymd analyze hydrogen_bonds -c A/config.yaml -c B/config.yaml --eq 10ns
```

Pass the same `--output-dir` to every command, or run them from the same
directory, so each one reads back the replicate results the others stored.

In a study, pass the study instead: `polyzymd analyze rmsf --study my_study`.
It reads the conditions and the equilibration window from `study.yaml`. With
`-c`, `--eq` defaults to `10ns`. For shorter runs, pass `--eq 0ns` or the window
you want.

## See also

- {doc}`analysis_compare_conditions` for comparing conditions step by step
- {doc}`../explanation/analysis_concepts` for how the analyses work
- {doc}`../reference/analysis_functions` for every shipped analysis function
- {doc}`own_analysis` to analyze the trajectories with your own tools
