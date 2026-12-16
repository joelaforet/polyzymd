# Parameterize a protein with OpenFF Rosemary

```{index} !rosemary, !openff-3.0.0, !protein force field
```

Parameterize a whole protein, including its mutations and modifications, with
OpenFF's Rosemary (`openff-3.0.0-rc1.offxml`) instead of ff14SB, in OPC3 water.
The fields are listed in [OpenFF Rosemary alpha](protein-rosemary-alpha) of
the configuration reference.

```{warning}
`openff-3.0.0-rc1.offxml` is a release candidate (and earlier `alpha` files are
alpha releases), not yet a finalized production release. The audit flags
prereleases with a warning (`parameters.rosemary_alpha`).
```

:::{note}
Run `polyzymd` from the `build` pixi environment (`pixi run -e build ...`).
:::

```{figure} ../_static/diagrams/rosemary_routing.svg
:alt: Three force-field routing lanes comparing the default production path (ff14SB, Sage 2.3.0, TIP3P, and optional GLYCAM06j or NAGL sites), the whole-system Rosemary path (openff-3.0.0-rc1.offxml, NAGL, and OPC3), and the benchmarking hybrid (Rosemary protein with GLYCAM06j glycans and OPC3).
:width: 100%

Parameterization routes for proteins and modifications. Use the default path
for production runs, the whole-system Rosemary path for unified OpenFF
parameterization, or the benchmarking hybrid to compare Rosemary and GLYCAM06j
glycans on the same protein.
```

## Step 1: Use Rosemary for the protein

```yaml
solutes:
  - type: protein
    pdb_path: "structures/enzyme.pdb"
    force_field: ["openff-3.0.0-rc1.offxml"]
    charges: {method: nagl, model: "openff-gnn-am1bcc-1.0.0.pt"}
```

`openff-3.0.0-rc1.offxml` is the newest Rosemary release candidate installed by
the pixi environments (`openff-forcefields >= 2026.11.0`). Earlier alpha
candidates (`openff_no_water-3.0.0-alpha2b.offxml`, `alpha0`) and future final
`openff-3.0.0.offxml` releases are also accepted. Rosemary must be the protein's
only force field file, and NAGL charges the whole protein molecule.

## Step 2: Use OPC3 water

OpenFF pairs Rosemary with OPC3 water. Set the water model:

```yaml
solvent:
  force_field: ["openff-3.0.0-rc1.offxml"]
  water:
    model: "opc3"
```

PolyzyMD loads the force fields in this order: the protein's (Rosemary), then
`solvent.force_field`, then `opc3.offxml`. `openff-3.0.0-rc1.offxml` bundles
OPC3 water and its AmberTools 12-6 ion parameters, and `opc3.offxml` ensures
OPC3 water and matched ions apply cleanly even with earlier water-free alpha
files (`openff_no_water-3.0.0-alpha2b.offxml`). See [Water Models](water-models).

With any other water model the build stops at the audit:

```text
FAIL  solvent.rosemary_water  system  trpcage (openff_no_water-3.0.0-alpha2b.offxml) is on
      OpenFF Rosemary, which OpenFF pairs with OPC3 water, but the water is tip3p. ...
```

To keep another water model on purpose, for example to compare with earlier
TIP3P runs, accept the check with a reason:

```yaml
modeling_exceptions:
  - check: solvent.rosemary_water
    reason: "TIP3P on purpose: compared with our earlier TIP3P runs of this enzyme"
```

The build record then lists the finding as ACCEPTED, with the reason.

## Step 3: Add changes without parameter sets

Mutations and modifications work as on ff14SB, but the protein doesn't take
`modification_parameters`. Rosemary parameterizes every atom of the protein
component, including glycans and attached groups. A config with both is
refused, with one exception (below). For glycans on GLYCAM06j in a
production run, keep the protein on ff14SB.

The audit reports glycans under Rosemary as an INFO line of
`parameters.glycan_force_field`: "glycans parameterized by Rosemary
(whole-protein mode)".

### Benchmarking: GLYCAM06j glycans on a Rosemary protein

To compare Rosemary's glycans with GLYCAM06j's on the same protein, give the
glycans GLYCAM06j and nothing else:

```yaml
modification_parameters:
  glycan:
    force_field: [GLYCAM_06j-1.xml]
    charges: {method: library}
```

This hybrid is for benchmarking, not the recommended setup. Each glycan and
its linkage side chain (from CB outward) take GLYCAM06j's charges, terms, and
1-4 pairs, as on ff14SB; the rest of the protein stays on Rosemary with NAGL
charges. The charge the swap removes or adds (NAGL's sum over the site minus
GLYCAM06j's) is spread uniformly over the backbones (N, H, CA, HA, C, O) of
the linkage residue and the residues before and after it, so the protein
keeps its total charge. The shift per atom is recorded for each site and
bounded by `max_charge_shift` (0.005 e per atom by default). An O-glycan on
serine moves the most charge, about 0.057 e, because GLYCAM06j's serine
linkage side chain is built to balance ff14SB's backbone; over three
backbones that is about 0.0034 e per atom. The audit marks the build with a WARN
of `parameters.glycan_force_field` ("Rosemary/GLYCAM06j hybrid") and checks
the shifted backbone charges.

Unlike the ff14SB path, Rosemary accepts a neutral N- or C-terminus (NH2 or
COOH, with no group attached). It charges whatever chemistry it is given. A
truncated chain is still better capped with ACE or NME, so that its ends are
not charged artificially.

## Step 4: Decide on the other components

Polymers, ligands, and co-solvents keep the force field they name. When they
are not on Rosemary, the audit adds an INFO line
(`parameters.rosemary_components`) that recommends Rosemary for them too.
This isn't an error. Rosemary is untested in production, so you may keep
Sage for them. To follow the recommendation, name the Rosemary file on those
solutes and in `solvent.force_field`; this release applies one force field
file to every molecule but the protein.

## Step 5: Build and read the audit

```bash
polyzymd build -c config.yaml
```

The audit recomputes the NAGL charges with the declared model and checks every
term against Rosemary. Expected audit lines in `build_provenance.md`:

| Status | Check | Meaning |
|--------|-------|---------|
| WARN | `parameters.rosemary_alpha` | Rosemary is an alpha release |
| PASS | `solvent.rosemary_water` | the water is OPC3 |
| INFO or PASS | `parameters.rosemary_components` | other components on another force field, or none |

"Methods to cite" lists OPC3 (Izadi and Onufriev, 2016) and the ion set
(Sengupta et al., 2021).

PolyzyMD decides which charges apply from the force field file itself, not its
name. A file that charges with NAGL takes `{method: nagl}`, and a file with
protein library charges takes `{method: library}`. Every NAGL component in a
build uses one model, so the protein's model must match that of any
NAGL-charged ligand, polymer, or co-solvent.
