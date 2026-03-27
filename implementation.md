# Phase 83 — PDB Structure Parsing: Binding Site Residues

**Version:** 1.1 | **Tier:** Micro | **Date:** 2026-03-27

## Goal
Fetch PDB entry 6OIM (KRAS G12C + sotorasib/AMG-510) from RCSB and extract binding site residues within 5A of ligand. Structural biology integration for drug discovery.

CLI: `python main.py --pdb 6OIM --distance 5.0`

Outputs: binding_site_residues.csv, pdb_summary.json, binding_site_summary.txt

## Logic
1. Fetch entry metadata from RCSB REST API (`/rest/v1/core/entry/{pdb_id}`)
2. Download PDB coordinate file (`/download/{pdb_id}.pdb`)
3. Parse ATOM (protein) and HETATM (ligand) records, exclude solvents (HOH/DOD/WAT)
4. For each protein atom, compute Euclidean distance to nearest ligand atom
5. Group by residue, keep min distance; filter by cutoff
6. Save sorted binding site residues

## Key Concepts
- **RCSB PDB REST API**: entry metadata + coordinate file download
- **PDB format**: ATOM records (cols 31-54 = x,y,z), HETATM for ligands
- **Binding site**: protein residues with any atom within N angstroms of any ligand atom
- **Covalent inhibitor**: CYS12 is the covalent attachment point for AMG-510 (sotorasib)
- **Ligands in 6OIM**: GDP (cofactor), MG (magnesium), MOV (AMG-510/sotorasib)

## Verification Checklist
- [x] --help works
- [x] PDB file downloads (6OIM, 1.65A resolution, X-ray)
- [x] 43 binding site residues extracted at 5.0A cutoff
- [x] CYS12 is closest residue (1.81A — covalent bond)
- [x] GDP, MG, MOV ligands identified
- [x] CSV output with chain, resnum, resname, min_distance

## Risks (resolved)
- Ligand identification: MOV is the sotorasib ligand code (not obvious from name)
- Multi-chain/multi-model files: 6OIM has single chain A — no issues
- Large PDB files: 1336 atoms, fast parsing

## Results
| Metric | Value |
|--------|-------|
| PDB | 6OIM (KRAS G12C + AMG-510) |
| Resolution | 1.65 A |
| Protein atoms | 1336 |
| Ligand atoms | 70 (GDP + MG + MOV) |
| Binding site residues | 43 (at 5.0A cutoff) |
| Closest residue | CYS12 at 1.81A (covalent bond) |
| Cost | $0.00 |

Key finding: CYS12 is at 1.81A — consistent with covalent bond (typical C-S ~1.8A). The binding site includes key Switch II residues (59-68) and P-loop residues (10-17), confirming the allosteric pocket that sotorasib targets.
