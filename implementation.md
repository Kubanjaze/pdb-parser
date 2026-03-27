# Phase 83 — PDB Structure Parsing (pdb-parser)

## Version: 1.0 (Plan)

## Goal
Fetch PDB entry 6OIM (KRAS G12C with sotorasib/AMG-510) from the RCSB REST API and extract binding site residues within 5 angstroms of the ligand. Demonstrate programmatic access to structural biology data for drug discovery integration.

## CLI
```bash
PYTHONUTF8=1 python main.py --pdb 6OIM --distance 5.0
```

### Arguments
| Flag | Default | Description |
|------|---------|-------------|
| `--pdb` | `6OIM` | PDB accession code |
| `--distance` | `5.0` | Distance cutoff in angstroms for binding site residues |
| `--output` | `output` | Output directory |

## Outputs
| File | Description |
|------|-------------|
| `output/binding_site_residues.csv` | Residue name, number, chain, min distance to ligand |
| `output/pdb_summary.json` | PDB entry metadata (title, resolution, method, ligands) |
| `output/binding_site_summary.txt` | Human-readable summary of binding site |

## Logic
1. Fetch PDB entry metadata via RCSB REST API (`https://data.rcsb.org/rest/v1/core/entry/{pdb_id}`)
2. Fetch PDB coordinate file in mmCIF or PDB format (`https://files.rcsb.org/download/{pdb_id}.pdb`)
3. Parse the PDB file to identify ligand atoms (HETATM records, excluding HOH/common solvents)
4. For each protein atom (ATOM records), compute distance to nearest ligand atom
5. Residues with any atom within the distance cutoff are classified as binding site residues
6. Save results as CSV and summary text

## Key Concepts
- RCSB PDB REST API for structural data access
- PDB file format parsing (ATOM/HETATM records)
- Euclidean distance calculation for binding site definition
- Structural biology in drug discovery context

## Verification Checklist
- [ ] `--help` works
- [ ] PDB file downloads successfully
- [ ] Binding site residues extracted (expect 15-30 residues for 5A cutoff)
- [ ] CSV output contains residue name, number, chain, distance
- [ ] Summary JSON contains title, resolution, ligand info
- [ ] Known residues present (C12 covalent attachment site, nearby residues)

## Risks
- **RCSB API rate limits or downtime**: Low risk; single request
- **PDB format parsing complexity**: Medium; may need to handle multi-model files
- **Ligand identification**: Need to correctly identify AMG-510/sotorasib ligand code
