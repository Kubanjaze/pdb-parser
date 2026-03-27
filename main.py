import sys
if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import argparse, os, json, math, warnings
warnings.filterwarnings("ignore")
import requests
import pandas as pd


def fetch_entry_info(pdb_id: str) -> dict:
    """Fetch PDB entry metadata from RCSB REST API."""
    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    data = resp.json()
    struct = data.get("struct", {})
    exptl = data.get("exptl", [{}])[0] if data.get("exptl") else {}
    cell = data.get("cell", {})
    return {
        "pdb_id": pdb_id,
        "title": struct.get("title", ""),
        "method": exptl.get("method", ""),
        "resolution": data.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0],
    }


def fetch_pdb_file(pdb_id: str) -> str:
    """Download PDB coordinate file."""
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    return resp.text


def parse_atoms(pdb_text: str):
    """Parse ATOM and HETATM records from PDB file."""
    atoms = []
    hetatms = []
    solvents = {"HOH", "DOD", "WAT"}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  "):
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            resname = line[17:20].strip()
            resnum = line[22:26].strip()
            chain = line[21].strip()
            atoms.append({"type": "ATOM", "resname": resname, "resnum": resnum,
                          "chain": chain, "x": x, "y": y, "z": z})
        elif line.startswith("HETATM"):
            resname = line[17:20].strip()
            if resname in solvents:
                continue
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            resnum = line[22:26].strip()
            chain = line[21].strip()
            hetatms.append({"type": "HETATM", "resname": resname, "resnum": resnum,
                            "chain": chain, "x": x, "y": y, "z": z})
    return atoms, hetatms


def find_binding_site(atoms, hetatms, cutoff: float) -> pd.DataFrame:
    """Find protein residues within cutoff distance of any ligand atom."""
    if not hetatms:
        return pd.DataFrame()

    # Pre-compute ligand coordinates
    lig_coords = [(h["x"], h["y"], h["z"]) for h in hetatms]

    residue_distances = {}  # (chain, resnum, resname) -> min_distance
    for atom in atoms:
        ax, ay, az = atom["x"], atom["y"], atom["z"]
        min_dist = min(math.sqrt((ax-lx)**2 + (ay-ly)**2 + (az-lz)**2) for lx, ly, lz in lig_coords)
        key = (atom["chain"], atom["resnum"], atom["resname"])
        if key not in residue_distances or min_dist < residue_distances[key]:
            residue_distances[key] = min_dist

    # Filter by cutoff
    binding = []
    for (chain, resnum, resname), dist in sorted(residue_distances.items(), key=lambda x: x[1]):
        if dist <= cutoff:
            binding.append({"chain": chain, "resnum": resnum, "resname": resname, "min_distance": round(dist, 2)})

    return pd.DataFrame(binding)


def main():
    parser = argparse.ArgumentParser(
        description="Phase 83 — PDB structure parsing: extract binding site residues",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--pdb", default="6OIM", help="PDB accession code")
    parser.add_argument("--distance", type=float, default=5.0, help="Distance cutoff (angstroms)")
    parser.add_argument("--output-dir", default="output")
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    print(f"\nPhase 83 — PDB Binding Site Extraction")
    print(f"PDB: {args.pdb} | Distance cutoff: {args.distance} A\n")

    # Step 1: Entry info
    print("Fetching entry metadata...")
    info = fetch_entry_info(args.pdb)
    print(f"  Title: {info['title'][:80]}")
    print(f"  Method: {info['method']} | Resolution: {info['resolution']} A")

    # Step 2: Download PDB
    print("Downloading PDB file...")
    pdb_text = fetch_pdb_file(args.pdb)
    atoms, hetatms = parse_atoms(pdb_text)
    ligand_names = set(h["resname"] for h in hetatms)
    print(f"  Protein atoms: {len(atoms)} | Ligand atoms: {len(hetatms)}")
    print(f"  Ligands found: {', '.join(ligand_names)}")

    # Step 3: Binding site
    print(f"\nExtracting binding site (cutoff={args.distance} A)...")
    bs_df = find_binding_site(atoms, hetatms, args.distance)
    print(f"  Binding site residues: {len(bs_df)}")
    if not bs_df.empty:
        print(f"\n  {'Chain':>5} {'Res#':>4} {'Name':>4} {'Dist':>6}")
        print(f"  {'─'*22}")
        for _, r in bs_df.head(20).iterrows():
            print(f"  {r['chain']:>5} {r['resnum']:>4} {r['resname']:>4} {r['min_distance']:>6.2f}")

    # Save
    bs_df.to_csv(os.path.join(args.output_dir, "binding_site_residues.csv"), index=False)
    with open(os.path.join(args.output_dir, "pdb_summary.json"), "w") as f:
        json.dump({**info, "ligands": list(ligand_names), "binding_site_count": len(bs_df)}, f, indent=2)

    report = (
        f"\nPhase 83 — PDB Binding Site Report\n{'='*45}\n"
        f"PDB: {args.pdb}\n"
        f"Title: {info['title'][:80]}\n"
        f"Resolution: {info['resolution']} A\n"
        f"Ligands: {', '.join(ligand_names)}\n"
        f"Binding site residues ({args.distance} A): {len(bs_df)}\n"
        f"Cost: $0.00\n"
    )
    print(report)
    with open(os.path.join(args.output_dir, "binding_site_summary.txt"), "w") as f:
        f.write(report)
    print("Done.")


if __name__ == "__main__":
    main()
