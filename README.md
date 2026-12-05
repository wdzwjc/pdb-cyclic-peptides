# PDB Cyclic Peptide Atlas

A comprehensive, high-recall catalog of **cyclic peptides (CPs) and macrocyclic peptides** mined from the entire Protein Data Bank (PDB) mmCIF archive (`<= 256` heavy atoms), grouped by **2D molecular graph** with interactive **3D experimental coordinates**.

## Live Website

Browse, filter (including heavy atom count ranges such as 40–60, macrocycle ring size, residue count, cyclization type, canonical vs. non-canonical, and confidence tier), and inspect interactive 2D + 3D structures on GitHub Pages.

## Methodology (Vilya-Aligned, High-Recall Two-Tier Classification)

Following **Vilya-1** ([arXiv:2607.09998](https://arxiv.org/abs/2607.09998)) and **Vilya-2 / Riptides** ([arXiv:2607.25156](https://arxiv.org/abs/2607.25156)), molecules are modeled using a **uniform all-atom covalent graph** built directly from PDB mmCIF Model 1 heavy-atom coordinates:

1. **Exact All-Atom Graph Construction (`cp_filter.py`)**:
   - Intra-residue bonds and formal charges from the official wwPDB Chemical Component Dictionary (`components.cif.gz`).
   - Sequential polymer bonds (standard `C-N` peptide bonds + `C-O` depsipeptide/non-standard backbone fallback).
   - Intra-ASU `_struct_conn` (`covale` and `disulf`) covalent linkages.
   - Strict element- and valence-guarded 3D covalent-distance fallback for unannotated head-to-tail, disulfide, thioether, ester, or crosslink bonds.
   - Automatic merging of covalently linked small chains (e.g., peptide + chemical staple/linker like TBMB/TATA, N/C caps, multi-chain disulfide dimers) while severing covalent attachments to large protein receptors (`> 256` heavy atoms) so covalent-warhead cyclic peptides are retained.

2. **Three-Tier High-Recall Confidence Classification**:
   - **High-Confidence CPs**: Clean, single-component, non-overlapping 3D structures with a macrocyclic ring `>= 12` heavy atoms (via Minimum Cycle Basis or transannularly bridged rings `>= 7`) plus peptidic criteria:
     - `polypeptide_macrocycle`: `>= 3` peptide residues with at least 1 ring amide or `>= 2` peptide residues in the macrocycle ring.
     - `peptidic_macrocycle_3plus_amides`: `>= 3` internal amide/thioamide bonds in the macrocycle ring (Vilya-1 CSD criterion).
     - `cyclic_depsipeptide`: `>= 2` ring amides + `>= 1` ring ester.
     - `peptidic_macrocycle_aa_motifs`: `>= 2` ring amides + `>= 2` alpha/beta/dehydro-AA ring motifs.
     - `modified_cyclic_peptide_ripp`: `>= 2` ring amides + azole/disulfide/thioether in the ring.
   - **Lower-Confidence / Borderline CPs**: Clean, single-component 3D structures that are chemically borderline:
     - `small_ring_9_11_cp`: 9–11 atom cyclic peptides (e.g., cyclic tripeptides, `Cys-X-Cys` disulfide loops).
     - `low_amide_peptidomimetic_2amides` / `low_amide_hybrid_macrocycle`: `>= 12`-atom ring with 1–2 ring amides plus amino-acid/ester/urea/sulfonamide/azole/triazole character (e.g., FK506, rapamycin, HCV macrocyclic peptidomimetics).
     - `peptidomimetic_heterocycle_macrocycle` and `unusual_polypeptide_cycle`.
   - **Manually Examined / Incomplete (`review`)**: Quarantined structural edge cases retained so no real cyclic peptide is ever silently dropped:
     - `gapped_annotated_cp`: Real PDB-annotated cyclic peptides (head-to-tail, disulfide, lactam staple, or selenoether in `_struct_conn`) whose resolved 3D coordinates are missing disordered loop residues so the resolved graph appears open or broken.
     - `disconnected_fragments_review` / `overlapping_atoms_review`: Multi-fragment or steric-overlap structures separated for manual inspection.
   - **Excluded Non-Peptide Macrocycles & Artifacts**: Tetrapyrroles/hemes/chlorophylls/corrins, circular DNA/RNA/cyclic dinucleotides, cyclodextrins, crown ethers, zero-amide polyketide macrolides, CA-only `UNK` traces, and altloc/microheterogeneity overlaps.

3. **2D Molecular Graph Grouping (`merge_and_group.py`)**:
   - All instances are standardized with RDKit (`Uncharger` + `AssignStereochemistryFrom3D`) and grouped by **canonical isomeric SMILES**.
   - Stereoisomers sharing identical 2D connectivity (`canonical_connectivity_smiles`) are cross-linked in the UI.
   - 2D depictions are pre-rendered with RDKit `rdCoordGen` with the largest macrocyclic ring highlighted.

## Filter Pipeline Code (`filter_code/`)

- [`build_ccd_index.py`](filter_code/build_ccd_index.py): Parses wwPDB `components.cif.gz` into a fast lookup index.
- [`cp_filter.py`](filter_code/cp_filter.py): Core all-atom PDB mmCIF parser, cyclic peptide classifier, 2D canonicalizer, and 3D MOL exporter.
- [`run_shard.py`](filter_code/run_shard.py): Multiprocessing SLURM shard driver (`8 x 64` CPU cores).
- [`merge_and_group.py`](filter_code/merge_and_group.py): Deduplicates, groups by 2D molecular graph, renders 2D SVGs, and builds chunked static JSON assets for the website.

### Running the Filter Locally or on SLURM

```bash
# 1. Build wwPDB CCD index
python build_ccd_index.py --ccd components.cif.gz --out ccd_index.pkl

# 2. Scan PDB mmCIF mirror in parallel (e.g., 8 SLURM array shards x 64 CPUs)
python run_shard.py \
  --pdb-root /scratch/share/PDB \
  --ccd-index ccd_index.pkl \
  --out-dir out_shards \
  --shard-id 0 --num-shards 8 --workers 64

# 3. Merge shards, group by 2D graph, and build website data
python merge_and_group.py --shards-dir out_shards --out-dir web/data --workers 32
```
