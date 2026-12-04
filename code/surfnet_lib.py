
import os
import requests
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.ndimage import label

VDW_RADII = {
    'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80,
    'P': 1.80, 'F': 1.47, 'CL': 1.75, 'BR': 1.85,
    'I': 1.98, 'FE': 1.40, 'ZN': 1.39, 'MG': 1.73
}


# ----------------------------------------------------------------------------
# Downloading / resolving inputs
# ----------------------------------------------------------------------------
def fetch_pdb(pdb_id, dest_dir):
    """Downloads a 4-character PDB coordinate file from RCSB into dest_dir
    (skipped if the file is already there). Returns the file path."""
    pdb_id = pdb_id.upper().strip()
    os.makedirs(dest_dir, exist_ok=True)
    fname = os.path.join(dest_dir, f"{pdb_id}.pdb")
    if os.path.exists(fname) and os.path.getsize(fname) > 0:
        return fname
    r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=60)
    if r.status_code != 200 or "ATOM  " not in r.text:
        raise ValueError(f"Failed to download PDB '{pdb_id}'.")
    with open(fname, "w") as f:
        f.write(r.text)
    return fname


def resolve_receptor(query, organism="Homo sapiens", dest_dir="."):
    """Accepts either a 4-character PDB ID (e.g., '1MBN') or a gene symbol (e.g., 'MB').
    Returns (pdb_file_path, pdb_id)."""
    q = query.upper().strip()
    if len(q) == 4 and q[0].isdigit():
        return fetch_pdb(q, dest_dir), q

    nodes = [
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": "rcsb_entity_source_organism.rcsb_gene_name.value",
                        "operator": "exact_match", "value": q}},
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": "entity_poly.rcsb_sample_sequence_length",
                        "operator": "greater_or_equal", "value": 80}},
    ]
    if organism:
        nodes.append({"type": "terminal", "service": "text",
                      "parameters": {"attribute": "rcsb_entity_source_organism.ncbi_scientific_name",
                                     "operator": "exact_match", "value": organism}})

    payload = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 3},
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]
        }
    }
    resp = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=payload, timeout=60)
    hits = resp.json().get("result_set", []) if resp.status_code == 200 and resp.text.strip() else []
    if not hits:
        raise ValueError(f"No PDB structure found for '{q}'.")
    best_id = hits[0]["identifier"]
    return fetch_pdb(best_id, dest_dir), best_id


def fetch_ligand(lig_code, dest_file, source_pdb=None):
    """Gets 3D heavy-atom coordinates for a 3-letter PDB ligand code and saves
    them to dest_file (skipped if already present).

    Order of attempts: (1) the ligand as it appears in source_pdb, (2) RCSB ideal /
    model coordinates for the chemical component, (3) the best-resolution PDB
    entry that contains the ligand."""
    lig_code = lig_code.upper().strip()
    if os.path.exists(dest_file) and os.path.getsize(dest_file) > 0:
        return dest_file
    os.makedirs(os.path.dirname(dest_file) or ".", exist_ok=True)

    def _extract(text):
        lines, ch0, res0 = [], None, None
        for line in text.splitlines():
            if line.startswith("HETATM") and line[17:20].strip() == lig_code:
                ch, res = line[21], line[22:26]
                if ch0 is None:
                    ch0, res0 = ch, res
                if ch == ch0 and res == res0:
                    lines.append(line + "\n")
        return lines

    if source_pdb:
        r = requests.get(f"https://files.rcsb.org/download/{source_pdb.upper()}.pdb", timeout=60)
        if r.status_code == 200:
            extracted = _extract(r.text)
            if extracted:
                with open(dest_file, "w") as f:
                    f.writelines(extracted)
                return dest_file

    for suffix in ("ideal.pdb", "model.pdb"):
        r = requests.get(f"https://files.rcsb.org/ligands/download/{lig_code}_{suffix}", timeout=60)
        if r.status_code == 200 and ("ATOM  " in r.text or "HETATM" in r.text):
            with open(dest_file, "w") as f:
                f.write(r.text)
            return dest_file

    query = {
        "query": {"type": "terminal", "service": "text",
                  "parameters": {"attribute": "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                                 "operator": "exact_match", "value": lig_code}},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 3},
                            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]}
    }
    sr = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=query, timeout=60)
    if sr.status_code == 200 and sr.text.strip():
        for h in sr.json().get("result_set", []):
            pr = requests.get(f"https://files.rcsb.org/download/{h['identifier']}.pdb", timeout=60)
            if pr.status_code == 200:
                extracted = _extract(pr.text)
                if extracted:
                    with open(dest_file, "w") as f:
                        f.writelines(extracted)
                    return dest_file

    raise ValueError(f"Could not retrieve ligand '{lig_code}'.")



def load_apo_receptor(pdb_file, chain_id="A"):
    """Strips crystallographic waters (HOH) and heteroatoms (HETATM); extracts heavy atoms."""
    parser = PDBParser(QUIET=True)
    model = parser.get_structure("rec", pdb_file)[0]
    chains = [c.id for c in model]
    if chain_id not in chains:
        chain_id = chains[0]

    clean_lines = []
    with open(pdb_file, "r") as f:
        for line in f:
            if line.startswith("ATOM  ") and line[21] == chain_id:
                clean_lines.append(line)

    coords, radii = [], []
    for res in model[chain_id]:
        if res.id[0] == ' ':
            for atom in res:
                el = atom.element.strip().upper()
                if el != 'H':
                    coords.append(atom.get_coord())
                    radii.append(VDW_RADII.get(el, 1.70))

    return np.array(coords, dtype=np.float64), np.array(radii, dtype=np.float64), "".join(clean_lines), chain_id


def load_ligand(lig_file):
    """Loads heavy-atom coordinates, radii, and PDB atom labels for a ligand."""
    parser = PDBParser(QUIET=True)
    model = parser.get_structure("lig", lig_file)[0]
    coords, radii, records = [], [], []
    for ch in model:
        for res in ch:
            for atom in res:
                el = atom.element.strip().upper()
                if el != 'H':
                    coords.append(atom.get_coord())
                    radii.append(VDW_RADII.get(el, 1.70))
                    records.append((atom.get_name(), res.get_resname(), el))
    return np.array(coords, dtype=np.float64), np.array(radii, dtype=np.float64), records



# SURFNET cleft detection (the paper replication)

def detect_surfnet_clefts(coords, radii, min_r=1.4, max_r=3.5, spacing=1.0):
    """
    SURFNET sphere-filling with burial-depth filtering (>= 4 receptor atoms within 6.5 A)
    and 6-connected 1.0 A voxel clustering. Ranks clefts strictly by descending volume.
    """
    tree = cKDTree(coords)
    max_r_atom = np.max(radii)
    pairs = tree.query_pairs(r=(2 * max_r + 2 * max_r_atom), output_type='ndarray')

    centers, s_radii = [], []
    for i, j in pairs:
        p1, p2 = coords[i], coords[j]
        r1, r2 = radii[i], radii[j]
        vec = p2 - p1
        d = np.linalg.norm(vec)
        if d <= (r1 + r2):
            continue

        rs = (d - r1 - r2) / 2.0
        if rs < min_r or rs > max_r:
            continue

        c = p1 + (vec / d) * (r1 + rs)
        valid = True
        for k in tree.query_ball_point(c, r=(rs + max_r_atom)):
            if k == i or k == j:
                continue
            clr = np.linalg.norm(coords[k] - c) - radii[k]
            if clr < rs:
                rs = clr
                if rs < min_r:
                    valid = False
                    break

        if valid and (min_r <= rs <= max_r) and len(tree.query_ball_point(c, r=6.5)) >= 4:
            centers.append(c)
            s_radii.append(rs)

    centers = np.array(centers)
    s_radii = np.array(s_radii)
    if len(centers) == 0:
        return []

    pad = np.max(s_radii) + 2.0
    min_b = np.min(centers, axis=0) - pad
    max_b = np.max(centers, axis=0) + pad
    shape = np.ceil((max_b - min_b) / spacing).astype(int)
    grid = np.zeros(shape, dtype=bool)

    for c, r in zip(centers, s_radii):
        lo = np.floor((c - r - min_b) / spacing).astype(int)
        hi = np.ceil((c + r - min_b) / spacing).astype(int)
        gx, gy, gz = np.meshgrid(
            np.arange(lo[0], hi[0] + 1),
            np.arange(lo[1], hi[1] + 1),
            np.arange(lo[2], hi[2] + 1),
            indexing='ij'
        )
        pts = min_b + np.stack([gx, gy, gz], axis=-1) * spacing
        grid[lo[0]:hi[0]+1, lo[1]:hi[1]+1, lo[2]:hi[2]+1] |= (np.sum((pts - c) ** 2, axis=-1) <= r ** 2)

    labeled, n_comp = label(grid)
    clefts = []
    for cid in range(1, n_comp + 1):
        idx = np.argwhere(labeled == cid)
        wpts = min_b + idx * spacing
        clefts.append({
            "volume_A3": round(len(idx) * (spacing ** 3), 2),
            "centroid": np.mean(wpts, axis=0),
            "coords": wpts
        })

    clefts.sort(key=lambda x: x["volume_A3"], reverse=True)
    for rank, c in enumerate(clefts, start=1):
        c["rank"] = rank
    return clefts

# Ligand-fit extension

def voxel_volume(coords, radii, spacing=1.0):
    """Computes van der Waals volume of a ligand on a 1.0 A 3D grid."""
    pad = np.max(radii) + 1.0
    min_b = np.min(coords, axis=0) - pad
    max_b = np.max(coords, axis=0) + pad
    shape = np.ceil((max_b - min_b) / spacing).astype(int)
    grid = np.zeros(shape, dtype=bool)
    for c, r in zip(coords, radii):
        lo = np.floor((c - r - min_b) / spacing).astype(int)
        hi = np.ceil((c + r - min_b) / spacing).astype(int)
        gx, gy, gz = np.meshgrid(
            np.arange(lo[0], hi[0] + 1),
            np.arange(lo[1], hi[1] + 1),
            np.arange(lo[2], hi[2] + 1),
            indexing='ij'
        )
        pts = min_b + np.stack([gx, gy, gz], axis=-1) * spacing
        grid[lo[0]:hi[0]+1, lo[1]:hi[1]+1, lo[2]:hi[2]+1] |= (np.sum((pts - c) ** 2, axis=-1) <= r ** 2)
    return float(np.sum(grid) * (spacing ** 3))


def evaluate_rank1_fit(cleft1, lig_coords, lig_radii, rec_coords, rec_radii):
    """
    Docks candidate ligand into Cleft 1 via 300 SO(3) rotations across interior core anchors
    and computes a bounded 0-100% Specificity Score with rigid-body clash tolerance:
      SPECIFIC FIT (>= 80% and clash fraction <= 12%),
      NON-SPECIFIC / PARTIAL FIT (45-80%),
      INCOMPATIBLE / STERIC REJECT (< 45%).
    Rotations use a fixed random seed (42) so results are reproducible.
    """
    v_lig = voxel_volume(lig_coords, lig_radii)
    v_cleft = cleft1["volume_A3"]
    occ = v_lig / v_cleft

    lig_centered = lig_coords - np.mean(lig_coords, axis=0)
    cleft_tree = cKDTree(cleft1["coords"])
    rec_tree = cKDTree(rec_coords)
    max_rec_r = np.max(rec_radii)

    clearances, _ = rec_tree.query(cleft1["coords"])
    deepest_pt = cleft1["coords"][int(np.argmax(clearances))]
    anchors = [cleft1["centroid"], deepest_pt]

    rotations = Rotation.random(300, random_state=42).as_matrix()
    best_pose = None
    best_obj = -1e9

    for rot in rotations:
        rotated = lig_centered @ rot.T
        for anchor in anchors:
            cand = rotated + anchor
            dists, _ = cleft_tree.query(cand)
            containment = float(np.mean(dists <= 2.0))

            clashes = 0
            for pos, rl in zip(cand, lig_radii):
                idxs = rec_tree.query_ball_point(pos, r=rl + max_rec_r)
                if any(np.linalg.norm(pos - rec_coords[i]) < (rl + rec_radii[i] - 0.75) for i in idxs):
                    clashes += 1

            clash_frac = clashes / max(len(lig_coords), 1)
            obj = (containment * 120.0) - (clash_frac * 250.0)
            if obj > best_obj:
                best_obj = obj
                best_pose = (cand, containment, clashes)

    placed_coords, containment, clashes = best_pose

    # steric term (max 55 points)
    clash_frac = clashes / max(len(lig_coords), 1)
    excess_clash = max(0.0, clash_frac - 0.08)
    s_steric = max(0.0, 1.0 - (excess_clash * 4.5)) * 55.0

    # volume-occupancy term (max 45 points)
    if occ > 0.80:
        s_vol = 0.0
    elif 0.18 <= occ <= 0.45:
        s_vol = 45.0
    elif occ < 0.18:
        s_vol = 45.0 * float(np.exp(-0.5 * ((occ - 0.18) / 0.06) ** 2))
    else:
        s_vol = 45.0 * float(np.exp(-0.5 * ((occ - 0.45) / 0.10) ** 2))

    # burial gate: containment below 80% scales the whole score down
    burial_gate = min(containment / 0.80, 1.0) ** 2
    score = round((s_steric + s_vol) * burial_gate, 1)

    if score >= 80.0 and clash_frac <= 0.12:
        verdict = "SPECIFIC FIT"
    elif score >= 45.0:
        verdict = "NON-SPECIFIC / PARTIAL FIT"
    else:
        verdict = "INCOMPATIBLE / STERIC REJECT"

    return {
        "placed_coords": placed_coords,
        "score": score,
        "verdict": verdict,
        "v_lig": round(v_lig, 1),
        "v_cleft": v_cleft,
        "occ_pct": round(occ * 100, 1),
        "contain_pct": round(containment * 100, 1),
        "clashes": clashes
    }



# 3D rendering (optional; needs py3Dmol)

CLEFT_COLORS = ["#FF3B30", "#007AFF", "#34C759", "#FF9500", "#AF52DE"]


def _add_cleft_spheres(view, clefts):
    for idx, c in enumerate(clefts[:5]):
        col = CLEFT_COLORS[idx % len(CLEFT_COLORS)]
        pts = c["coords"][::2] if len(c["coords"]) > 600 else c["coords"]
        for pt in pts:
            view.addSphere({
                "center": {"x": float(pt[0]), "y": float(pt[1]), "z": float(pt[2])},
                "radius": 0.60, "color": col,
                "opacity": 0.55 if c["rank"] == 1 else 0.75
            })
        view.addLabel(
            f"{c['rank']}",
            {"position": {"x": float(c["centroid"][0]), "y": float(c["centroid"][1]), "z": float(c["centroid"][2])},
             "backgroundColor": col, "fontColor": "white", "fontSize": 15,
             "borderThickness": 1.5, "borderColor": "black", "alignment": "center", "inFront": True})


def render_cleft_ranking(clean_rec_pdb, clefts, out_html):
    """Writes an interactive WebGL page: receptor + top 5 SURFNET-ranked clefts."""
    import py3Dmol
    view = py3Dmol.view(width=880, height=560)
    view.addModel(clean_rec_pdb, "pdb")
    view.setStyle({"model": 0}, {"cartoon": {"color": "lightgray", "opacity": 0.85}})
    view.addSurface(py3Dmol.VDW, {"opacity": 0.55, "color": "brown"}, {"model": 0})
    _add_cleft_spheres(view, clefts)
    view.zoomTo()
    view.write_html(out_html)


def render_3d_scene(pdb_id, lig_code, clean_rec_pdb, rec_coords, clefts, fit, atom_records, out_html):
    """Writes an interactive WebGL page: receptor, ranked clefts, docked ligand, result banner."""
    import py3Dmol
    lig_lines = [
        f"HETATM{i:5d} {an:<4s} {rn:<3s} L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {el:>2s}\n"
        for i, ((x, y, z), (an, rn, el)) in enumerate(zip(fit["placed_coords"], atom_records), start=1)
    ]
    view = py3Dmol.view(width=880, height=560)
    view.addModel(clean_rec_pdb, "pdb")
    view.setStyle({"model": 0}, {"cartoon": {"color": "lightgray", "opacity": 0.85}})
    view.addSurface(py3Dmol.VDW, {"opacity": 0.55, "color": "grey"}, {"model": 0})
    view.addModel("".join(lig_lines), "pdb")
    view.setStyle({"model": 1}, {"stick": {"colorscheme": "greenCarbon", "radius": 0.28}})
    _add_cleft_spheres(view, clefts)

    cx = float(np.mean(rec_coords[:, 0]))
    ty = float(np.max(rec_coords[:, 1])) + 5.0
    cz = float(np.mean(rec_coords[:, 2]))
    banner_col = "#1E8E3E" if fit["score"] >= 80 else ("#E37400" if fit["score"] >= 45 else "#D93025")
    hud = (
        f"Receptor: {pdb_id} | Ligand: {lig_code} (Cleft 1)\n"
        f"Specificity: {fit['score']}% [{fit['verdict']}]\n"
        f"Occupancy: {fit['occ_pct']}% | Containment: {fit['contain_pct']}% | Clashes: {fit['clashes']}"
    )
    view.addLabel(hud, {"position": {"x": cx, "y": ty, "z": cz}, "backgroundColor": banner_col,
                        "fontColor": "white", "fontSize": 13, "borderThickness": 2,
                        "borderColor": "white", "inFront": True})
    view.zoomTo()
    view.write_html(out_html)
