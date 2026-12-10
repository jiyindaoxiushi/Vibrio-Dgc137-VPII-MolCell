# -*- coding: utf-8 -*-
"""
render_pymol_fig5a_figS11_interface.py
Reproduces the PyMOL session (structural_models/Dgc137_VpsR_docked_complex.pse),
representative polar-contact table (<=3.6 A, 55 deg criterion), and overview/close-up
structural views supporting Figure 5A and Figure S11.

Requires an active PyMOL Python environment (`pymol`, `numpy`).

Usage:
    python scripts/render_pymol_fig5a_figS11_interface.py --out-dir ./pymol_exports
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
REFINED_DIR = REPO_ROOT / "structural_models" / "refined_representatives"
RANK001_PDB = REFINED_DIR / "run_rank001_best_pas_rigidbody_7_refined.pdb"


def atom_info(cmd, index: int):
    atom = cmd.get_model(f"index {index}").atom[0]
    return atom.chain, atom.resn, atom.resi, atom.name


def select_polar_pairs(cmd, max_pairs: int = 5):
    raw = []
    for left, right in [
        ("chain A+B and (donor or acceptor)", "chain C+D and (donor or acceptor)"),
        ("chain C+D and (donor or acceptor)", "chain A+B and (donor or acceptor)"),
    ]:
        raw.extend(cmd.find_pairs(left, right, cutoff=3.6, angle=55, mode=1))

    candidates = {}
    for (_, i), (_, j) in raw:
        ai, aj = atom_info(cmd, i), atom_info(cmd, j)
        if ai[0] in "CD":
            i, j, ai, aj = j, i, aj, ai
        if ai[0] not in "AB" or aj[0] not in "CD":
            continue
        key = (ai[:3], aj[:3])
        distance = cmd.get_distance(f"index {i}", f"index {j}")
        if key not in candidates or distance < candidates[key][0]:
            candidates[key] = (distance, i, j, ai, aj)

    pool = sorted(candidates.values(), key=lambda item: item[0])
    if not pool:
        return []
    mids = [
        (
            np.asarray(cmd.get_atom_coords(f"index {item[1]}"))
            + np.asarray(cmd.get_atom_coords(f"index {item[2]}"))
        ) / 2.0
        for item in pool
    ]
    density = [sum(np.linalg.norm(mid - center) <= 11.0 for mid in mids) for center in mids]
    center = mids[int(np.argmax(density))]
    pool = [item for item, mid in zip(pool, mids) if np.linalg.norm(mid - center) <= 11.0]

    chosen, used = [], set()
    for item in pool:
        residues = {(item[3][0], item[3][2]), (item[4][0], item[4][2])}
        if residues <= used and len(chosen) >= 4:
            continue
        chosen.append(item)
        used |= residues
        if len(chosen) == max_pairs:
            break
    return chosen


def build_session_and_render(out_dir: Path, render_png: bool = False) -> None:
    import pymol
    pymol.finish_launching(["pymol", "-cq"])
    from pymol import cmd

    out_dir.mkdir(parents=True, exist_ok=True)
    cmd.reinitialize()
    cmd.load(str(RANK001_PDB), "rank001_best_PAS")
    cmd.hide("everything", "all")
    cmd.show("cartoon", "polymer")

    cmd.set_color("paper_peach", [245 / 255, 204 / 255, 188 / 255])
    cmd.set_color("paper_gray", [212 / 255, 212 / 255, 212 / 255])
    cmd.set_color("paper_lavender", [154 / 255, 154 / 255, 185 / 255])
    cmd.color("paper_gray", "chain A+B")
    cmd.color("paper_peach", "chain A+B and resi 1-131")
    cmd.color("paper_lavender", "chain C+D")
    cmd.set("cartoon_transparency", 0.52, "polymer")

    cmd.select("Dgc137_interface_all", "byres ((chain A+B) within 4.5 of (chain C+D))")
    cmd.select("VpsR_interface_all", "byres ((chain C+D) within 4.5 of (chain A+B))")

    pairs = select_polar_pairs(cmd, max_pairs=5)
    selections = []
    rows = []
    for number, (distance, i, j, ai, aj) in enumerate(pairs, 1):
        selections.extend([
            f"(chain {ai[0]} and resi {ai[2]})",
            f"(chain {aj[0]} and resi {aj[2]})",
        ])
        obj = f"polar_contact_{number}"
        cmd.distance(obj, f"index {i}", f"index {j}")
        cmd.set("dash_color", "black", obj)
        cmd.set("dash_width", 2.4, obj)
        cmd.set("dash_gap", 0.25, obj)
        cmd.set("label_color", "black", obj)
        cmd.set("label_size", 13, obj)
        rows.append({
            "contact": number,
            "Dgc137_residue": f"{ai[1]}{ai[2]}/{ai[0]}",
            "Dgc137_atom": ai[3],
            "VpsR_residue": f"{aj[1]}{aj[2]}/{aj[0]}",
            "VpsR_atom": aj[3],
            "distance_A": f"{distance:.2f}",
        })

    cmd.select("key_polar_contact_residues", " or ".join(selections))
    cmd.show("sticks", "key_polar_contact_residues")
    cmd.set("stick_radius", 0.22)
    cmd.color("paper_peach", "key_polar_contact_residues and chain A+B")
    cmd.color("paper_lavender", "key_polar_contact_residues and chain C+D")

    cmd.select("Dgc137_key_labels", "key_polar_contact_residues and chain A+B and name CA")
    cmd.select("VpsR_key_labels", "key_polar_contact_residues and chain C+D and name CA")
    cmd.label("Dgc137_key_labels or VpsR_key_labels", '"%s%s/%s" % (resn,resi,chain)')
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_size", 13)
    cmd.set("label_connector", 0)
    cmd.hide("labels", "Dgc137_key_labels or VpsR_key_labels")
    cmd.hide("labels", "polar_contact_*")

    cmd.group(
        "interface_selections",
        "Dgc137_interface_all VpsR_interface_all key_polar_contact_residues Dgc137_key_labels VpsR_key_labels",
    )
    cmd.group("polar_contacts", "polar_contact_*")
    cmd.orient("chain A+B and name CA")
    cmd.zoom("key_polar_contact_residues", 6)
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("depth_cue", 0)

    pse_path = out_dir / "Dgc137_VpsR_docked_complex.pse"
    csv_path = out_dir / "rank001_displayed_polar_contacts.csv"
    cmd.save(str(pse_path))
    with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    if render_png:
        cmd.set("cartoon_transparency", 0.0, "polymer")
        cmd.hide("dashes", "all")
        cmd.show("surface", "key_polar_contact_residues")
        cmd.set("transparency", 0.20, "key_polar_contact_residues")
        cmd.zoom("polymer", 7)
        cmd.png(str(out_dir / "Figure_S11a_rank001_overview.png"), width=1200, height=900, dpi=200, ray=1)

        cmd.hide("surface", "key_polar_contact_residues")
        cmd.set("cartoon_transparency", 0.52, "polymer")
        cmd.show("dashes", "polar_contact_*")
        cmd.zoom("key_polar_contact_residues", 6)
        cmd.png(str(out_dir / "Figure_S11b_rank001_closeup.png"), width=1500, height=1250, dpi=300, ray=1)

    print(f"Saved PyMOL session -> {pse_path}")
    print(f"Saved polar-contact table -> {csv_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build PyMOL session and render Figure 5A / Figure S11 interface views.")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "pymol_exports", help="Directory for exported .pse, CSV, and optional PNGs.")
    parser.add_argument("--render-png", action="store_true", help="Also ray-trace overview and close-up PNG views.")
    args = parser.parse_args()
    build_session_and_render(args.out_dir, render_png=args.render_png)


if __name__ == "__main__":
    main()
