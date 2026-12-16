# Hydrogen bonds implementation verification

This page records how `polyzymd analyze hydrogen_bonds` chooses donors and
acceptors, why it does not use MDAnalysis's charge-based guess, and what its
values were checked against.

## What the code does

1. The loader reads the partial charges and covalent bonds of the OpenMM
   system that PolyzyMD saves beside each segment's trajectory,
   `<segment>_system.xml`, including the charges of the `NonbondedForce`, the bonds of
   the `HarmonicBondForce`, and the constraints, which OpenMM uses for bonds
   to hydrogen and rigid water, without the hydrogen-hydrogen constraint of
   water. The topology PDB alone records bonds only for non-standard
   residues. On a lipase with an SBMA-EGMA polymer, that is 7,720 bonds for 78,410
   atoms, all in the polymer. For a GROMACS run the loader reads `prod.tpr`,
   whose bonds include constraints and the two O-H bonds of each SETTLE
   water, or, when MDAnalysis cannot read the TPR's version, the run's
   `.top`. On a 94,019-atom lysozyme-polymer run the `.top` gave the same
   63,403 bonds and the same charges as the TPR compiled from it by GROMACS
   2025, and `hydrogen_bonds` stored identical values from both.
2. `functions.hbond_atoms` chooses the donatable hydrogens, those bonded to
   N, O, or S, and the acceptors, every O and every N or S with at most two
   bonded atoms.
3. `functions.hydrogen_bonds` passes these atoms to MDAnalysis
   `HydrogenBondAnalysis` as selections, which pairs each hydrogen with its
   donor through the bonds and finds, on every frame, the donor-acceptor
   pairs within `d_a_cutoff` with the minimum image of the box and a
   donor-hydrogen-acceptor angle of at least `d_h_a_angle_cutoff`. Bonds
   within one residue are left out.

## Why not MDAnalysis's charge-based guess

`HydrogenBondAnalysis` can guess donors and acceptors from partial charges,
where a donor is an atom bonded to a hydrogen with a charge below -0.5, and an
acceptor is any atom with a charge below -0.5. On the same lipase system, with
the charges of its force field, that guess:

| | Atoms |
|---|---|
| Misses as donors | every backbone amide N-H (charge -0.42), Lys NZ, His ND1-HD1, Trp NE1 |
| Takes as acceptors | the quaternary ammonium nitrogen of SBMA (-0.60), Arg NE, NH1, and NH2, Asn ND2, some backbone N |
| Misses as acceptors | the ether oxygens of EGMA (-0.42), Met SD |

It found 69 donors, all in Arg, Asn, Gln, Ser, Thr, and Tyr side chains. A
nitrogen with four bonds, or three bonds in an amide or guanidinium group,
does not have a lone pair to accept a hydrogen bond, whatever its charge, so
PolyzyMD chooses by element and valency instead. Its donors are those of
MDTraj's Baker-Hubbard code, N-H and O-H, with S-H added; its acceptors are
restricted to atoms that keep a lone pair, where MDTraj takes every N and O. On the lipase system
the rule gives 318 donatable hydrogens and 1,314 acceptors among the protein
and polymer atoms, including His NE2 (unprotonated), Met SD, and every
carbonyl, carboxylate, hydroxyl, ether, ester, and sulfonate oxygen. The
chosen atoms are recorded in every report under `provenance.settings`.

## Why pairs are named by residue and monomer type

In `<s>_pairs`, a standard amino acid is named by its residue ID and any other
residue by its residue name. So `149-SBM` is residue 149 with any SBM monomer,
whichever chain and monomer it is. The polymers sample the protein surface
freely, and the replicates of a copolymer have different chains. The protein
residue and the monomer type are therefore what line up between replicates and
conditions. The value of a pair in a replicate is the fraction of its frames
with at least one such bond. A pair that forms in one replicate but never in
another has the value 0 in the other. This is a measured fraction, not a
missing one.

## What the tests check

`tests/analyses/test_hydrogen_bonds_functions.py` checks, on small synthetic
systems, the distance and angle limits, both directions between two groups,
bonds within one residue, the element and valency rule, the counts against an
independent calculation, lifetimes by residue and atom pairs, occupancies,
pair labels, and the results, settings, and refusals of `polyzymd analyze
hydrogen_bonds`; `tests/analyses/test_force_field_enrichment.py` checks the
reading of the system XML.

## Scope

The rule needs the bonds of every hydrogen of the groups; without the system
XML, or a topology with bonds, the analysis refuses to run unless the
hydrogens and acceptors are given as selections. The geometry is
MDAnalysis's, with the donor-acceptor distance and not the hydrogen-acceptor
distance. The counts depend on the cutoffs, which should be reported with the
results. On 716 frames of a 363 K lipase replicate with a 50:50 SBMA-EGMA
polymer, the default 3.5 Å counted 13.4 protein-polymer bonds per frame and
3.0 Å counted 8.8.

## See also

- [Hydrogen Bonds Quick Start](../how_to/hydrogen_bonds.md) (commands and settings)
- [How long polymer contacts last](../explanation/analysis_contact_lifetimes.md) (the lifetime estimator)
- [Shipped analysis functions](analysis_functions.md) (what each function measures)
