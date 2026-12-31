# Granzyme B substrate-binding dynamics: data and code

Figure source data, analysis code and molecular dynamics input files for a study
comparing human granzyme B bound to the tetrapeptide analogue Ac-IEPD-NME with a
matched substrate-free control.

> **Citation:** to be added on publication.

## What is here

| Path | Contents |
|---|---|
| `figures/` | Figures 1 to 5 as PNG (300 dpi) and vector PDF |
| `source-data/` | The per-residue and per-replicate values behind every figure and table |
| `scripts/` | Figure regeneration and plotting, plus the per-run GROMACS analysis |
| `md-inputs/` | Starting structures, topologies and all mdp files for both systems |

## Simulated systems

Both systems derive from PDB 1IAU. The holo system retains a non-covalent substrate
analogue, Ac-IEPD-NME, in the substrate-binding cleft; the apo system is the same
structure with chain B removed. Protein coordinates and all preparation parameters
are identical between them. `md-inputs/wt_holo_tip3p/build_ligand.py` documents how
the crystallographic aldehyde was replaced to give the non-covalent analogue.

Residues are numbered according to the chymotrypsinogen scheme. Six residues carry
insertion codes (36A, 36B, 145A, 172A, 184A, 188A), so the 226 modelled residues
occupy 220 unique position numbers. Filter the source-data CSVs on the `resid`
column, not `chain_position`.

## Simulation parameters

AMBER ff99SB-ILDN with TIP3P water, in a truncated octahedral box with a 10 A minimum
solute-to-boundary distance, neutralised with chloride. Production used a 2 fs timestep,
velocity-rescale coupling at 310 K and a Parrinello-Rahman barostat at 1 bar, particle-mesh
Ewald electrostatics, the Verlet cutoff scheme with `rcoulomb = rvdw = 1.0` nm, LINCS
constraints on bonds to hydrogen, and `DispCorr = EnerPres`. Solute coordinates only were
written every 10 ps.

Three independent replicates per system were run from distinct velocity seeds, each for
250 million steps (500 ns). One holo replicate stopped at 494.91 ns after a storage
failure, so every comparative analysis uses the matched **50 to 490 ns** window across all
six trajectories. The first 50 ns are excluded as early structural relaxation.

Production ran under GROMACS 2026.3; all analysis was run under GROMACS 2026.4. The two
versions are reported separately because the trajectories and the analysis outputs carry
different version labels.

## Reproducing the figures

```bash
cd scripts
python3 regenerate-figuredata.py   # needs only numpy
python3 make-figures.py
```

`regenerate-figuredata.py` rebuilds the source-data CSVs for Figures 1, 3, 4 and 5 from the
raw per-run analysis output and checks 53 published quantities against them. It **writes
nothing unless all 53 pass**, so the deposited data cannot drift from the reported values
without the script failing loudly. It expects the per-run analysis output described below.

Figure 2, the peptide binding-pose clustering, sits outside that check and is not rebuilt by
the script. Its deposited source data, `source-data/fig2-cluster-assignments.csv`, holds the
per-frame cluster assignment for each of the 1,321 frames sampled at 1 ns spacing, at the
1.5 and 2.0 A cutoffs. The pairwise RMSD matrix behind panel A is computed from the
trajectories and is not deposited.

## What is not here

- **Production trajectories.** The six `prod.xtc` files total several gigabytes and are
  not distributed here. `scripts/analyse_500ns.sh` expects each run under
  `analysis_500ns/runs/<run>/` with `prod.xtc` and `sol.tpr` present. The fetch stage of
  that script, which pulled the trajectories from private storage, has been removed.
