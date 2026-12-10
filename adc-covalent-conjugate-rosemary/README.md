# Making and simulating a covalent antibody conjugate with Rosemary

`adc_rosemary_demo.ipynb` conjugates a maleimide-bearing peptide to an engineered cysteine on a
nanobody, then parameterizes and simulates the whole covalent complex with **OpenFF Rosemary
3.0.0-rc1**. Two PDB files in, solvated MD out, in about three minutes — docking included.

It was built to answer a specific doubt: that OpenFF could not simulate a conjugated antibody,
because the linker chemistry is in no residue library. It can, and the reason is structural rather
than lucky. `openff-3.0.0-rc1.offxml`'s `<LibraryCharges>` block has **12 entries** — OPC3 water,
the monoatomic ions, xenon — and no amino-acid residue templates at all, so none can be "missing"
for a conjugated cysteine. Valence and vdW parameters come from SMIRKS chemical perception and
charges from a graph neural network (NAGL) applied to the molecule as a whole. The new S–C bond
matched the generic pattern `[#16X2,#16X1-1,#16X3+1:1]-[#6X4:2]`.

So the usual blocker for ADC modeling — "my linker chemistry isn't in the force field's residue
library" — does not apply, because there is no residue library.

## What it does

| stage | what |
|---|---|
| receptor | PDB **6EZW**, an anti-HER3 llama VHH (128 residues), mutated **L12C** with PDBFixer |
| ligand | `Ac-X-AEAAAKEAAAK-NH2`, X = Lys(Nε-3-maleimidopropanoyl), an SMCC/BMPS-style warhead |
| loading | `openff-pablo`, with an `MLK` residue definition composed from the CCD's own lysine |
| docking | Meeko + AutoDock Vina, with only the linker arm rotatable |
| pose choice | best-scoring pose that puts an alkene carbon within 5 Å of Cys12's Sγ |
| conjugation | one RDKit reaction SMARTS → succinimidyl thioether, in a single 2,095-atom molecule |
| parameters | `openff-3.0.0-rc1.offxml`, NAGL charges included, in one `create_interchange` call |
| simulation | restrained vacuum minimization to close the bond, then solvated OPC3 / 0.1 M NaCl NPT |

A representative run: NAGL charged all 2,095 atoms in ~6 s, the restrained minimization closed the
docked 3.9 Å gap to a 1.84 Å thioether against the force field's 1.825 Å equilibrium, and 60 ps of
NPT (17k atoms, ~1 min on an M-series GPU) held the bond at 1.84 ± 0.05 Å with ~1 Å heavy-atom
RMSD on both partners.

## Running it

```bash
micromamba create -y -n adc-dock -f environment.yml   # see the file's note about nglview
micromamba run -n adc-dock jupyter lab
```

The notebook is committed **with outputs**, so it can be read without running. It writes everything
it needs into `work/`, which is not committed, and reuses `work/docked_demo.pdbqt` if it is there —
delete that file to dock again.

Docking is seeded and so are the MD velocities, but `PDBFixer.addSolvent` places ions by replacing
randomly chosen waters, unseeded, so each run is an independent sample rather than a bit-for-bit
repeat. The bond length and the RMSDs were stable across runs; nothing finer than that should be
read off a 60 ps trajectory.

## Notes from building it

Things that cost real debugging time, and might save you some:

- **The modified residue is composed, not hand-written.** `MLK` is just an acylated lysine, so
  `ResidueDefinition.react` couples 3-maleimidopropanoic acid (one line of SMILES) onto the CCD's
  own `LYS`, inheriting its 37 atom names, its leaving atoms and its stereocentre. Writing the
  residue out as a 40-atom mapped SMILES also works, but then every one of those atoms is yours to
  get right.
- **`ResidueDefinition.react` deletes matched atoms the product does not mention.** That is how the
  leaving water goes without being written as a product, but it also means unmapped *context* in a
  reactant SMARTS is destroyed: `[CX4H2][NX3+0:1]([H:2])[H]` takes lysine's CE with it. Match
  context with recursive SMARTS instead: `[NX3+0;$(N[CX4H2]):1]([H:2])[H]`.
- **Residues match on connectivity, not names,** so a definition's atom names need not be the file's
  — the names that come back on the loaded molecule are the file's.
- **`Molecule.from_rdkit` does not lose PDB metadata.** `to_rdkit()` writes RDKit's
  `AtomPDBResidueInfo`, `CombineMols` and `RunReactantInPlace` preserve it, and `from_rdkit` reads
  it back into `atom.name` and `atom.metadata`. A round trip through **SDF** is what loses it, since
  SDF has nowhere to put a residue — which is why the docked pose contributes coordinates only.
- **`RunReactantInPlace` is the reaction API to use on a posed molecule,** and the grouped form
  `([A].[B])>>([C])` is what makes the reaction fire *within* one combined molecule. Map the
  migrating hydrogen explicitly: a product template of `[#16X2:1]` alone leaves the sulfur with two
  hydrogens, because in a molecule with explicit hydrogens nothing removed it.
- **RDKit appends new atoms at the end of the molecule.** OpenFF builds its residue hierarchy from
  contiguous runs of atoms, so a residue whose atoms are scattered gets split in two and the written
  topology is unreadable as a chain. Sort the atoms by residue before converting.
- **`add_default_hierarchy_schemes(overwrite_existing=True)`** is required after writing atom
  metadata by hand, or `to_openmm()` silently ignores it.
- **`Molecule.from_rdkit` stores `residue_number` as an `int`,** where the PDB loaders store a
  `str`; OpenMM's PDB writer calls `len()` on it. And write intermediate PDBs with `keepIds=True`
  or every residue is renumbered, which breaks any later `resSeq 12` selection.
- **Solvate with `PDBFixer.addSolvent`, not `Modeller.addSolvent`.** The latter calls
  `createSystem()` internally to find the solute's charges, which demands an Amber template for
  every residue, and `MLK` has none: `ValueError: No template found for residue 129 (MLK)`. That is
  the exact limitation this notebook exists to show OpenFF does not have. PDBFixer also stamps out a
  pre-equilibrated water lattice, so the box starts near the right density.
- **Meeko's covalent protocol is AutoDock-GPU only** (two-point attractor / tethered), and
  `autodock-gpu` has no conda-forge osx-arm64 build — hence Vina plus explicit bond formation, with
  poses filtered on Sγ···C distance rather than score.
- **`RDKitMolCreate.from_pdbqt_mol` must be called once, not per pose:** poses come back as
  *conformers* of one molecule, so in a loop you get conformer 0 every time.
- **ProDy has no Python 3.13 build,** so meeko's `-i` input path is unavailable; use
  `mk_prepare_receptor.py --read_pdb`, which goes through gemmi.
- **`mk_prepare_ligand.py` does not write `REMARK INDEX MAP` unless you pass `--add_index_map`,**
  and even then it covers only the atoms that reach the PDBQT, since nonpolar hydrogens are merged
  away. `pose.GetSubstructMatch(docked_rdmol)` is one RDKit call, maps all 190 atoms, and is what
  the notebook uses. (`pm.atoms()` is separately unusable on current numpy: it still calls `np.int`.)

## What it is not

The notebook's last section says this at length. In short: 60 ps is a sanity check, not science; the
docking was deliberately stacked to produce a reactive geometry quickly and says nothing about where
this peptide binds; the Vina score is not an affinity for a covalent conjugate; the thioether carbon
is a new stereocentre and we take whichever diastereomer the pose implies; and retro-Michael
exchange and succinimide hydrolysis, which govern real maleimide-conjugate stability, are out of
reach of any fixed-topology force field. Rosemary 3.0.0-rc1 is a release candidate, and this sort of
shake-down is its stated purpose.
