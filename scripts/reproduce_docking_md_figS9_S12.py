# -*- coding: utf-8 -*-
"""
reproduce_docking_md_figS9_S12.py
Verifies all numerical metrics and structural interface residue lists supporting
Figure 5A, Figures S9–S12, and Table S2 directly from repository datasets and
refined PDB coordinates, and optionally regenerates Figures S9, S10, and S12.

Usage:
    python scripts/reproduce_docking_md_figS9_S12.py
    python scripts/reproduce_docking_md_figS9_S12.py --plot --out-dir ./reproduced_figures
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data" / "docking_and_md"
STRUCT_DIR = REPO_ROOT / "structural_models" / "refined_representatives"

COLORS = {"rank001": "#F5CCBC", "rank002": "#D4D4D4", "rank003": "#9A9AB9"}
MARKERS = {"rank001": "o", "rank002": "s", "rank003": "^"}
REFINED_RUNS = [
    ("R001 PAS", "run_rank001_best_pas_rigidbody_7_refined.pdb"),
    ("R001 site", "run_rank001_best_site_rigidbody_113_refined.pdb"),
    ("R002 PAS", "run_rank002_best_pas_rigidbody_561_refined.pdb"),
    ("R002 site", "run_rank002_best_site_rigidbody_68_refined.pdb"),
    ("R003 PAS", "run_rank003_best_pas_rigidbody_707_refined.pdb"),
    ("R003 site", "run_rank003_best_site_rigidbody_36_refined.pdb"),
]
POSE_ORDER = [label for label, _ in REFINED_RUNS]


def load_xvg(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line or line[0] in "#@":
            continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except ValueError:
                pass
    arr = np.asarray(rows, dtype=float)
    if len(arr) and arr[:, 0].max() > 100.0:
        arr[:, 0] /= 1000.0
    return arr


def load_heavy_atoms(pdb_path: Path):
    atoms = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM") and line[76:78].strip().upper() != "H":
            atoms.append((
                line[21],
                int(line[22:26]),
                line[17:20].strip(),
                np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
            ))
    return atoms


def verify_all() -> dict:
    print("=== [Fig. S9] Dgc137 homodimer 5-ns MD prescreening ===")
    s8_dir = DATA_DIR / "figS9_dgc137_md_prescreening"
    for rank in ("rank001", "rank002", "rank003"):
        bb = load_xvg(s8_dir / rank / "Backbone_AB_rmsd_cluster.xvg")
        pas = load_xvg(s8_dir / rank / "PAS2_Backbone_rmsd_cluster.xvg")
        ggd = load_xvg(s8_dir / rank / "GGDEF2_Backbone_rmsd_cluster.xvg")
        ab = load_xvg(s8_dir / rank / "AB_contacts.xvg")
        pct = 100.0 * ab[:, 1] / ab[0, 1]
        print(
            f"  {rank}: n={len(bb)} frames, max dimer RMSD={bb[:,1].max():.4f} nm, "
            f"max PAS={pas[:,1].max():.4f} nm, max GGDEF={ggd[:,1].max():.4f} nm, "
            f"A-B contacts init={int(ab[0,1])} ({pct.min():.1f}%–{pct.max():.1f}%)"
        )
        assert bb[:, 1].max() < 0.55

    print("=== [Fig. S10 & Table S2] HADDOCK3 docking & flexible refinement ===")
    s9_dir = DATA_DIR / "figS10_docking_and_refinement"
    total_poses = 0
    for rank in ("rank001", "rank002", "rank003"):
        with (s9_dir / f"{rank}_geometry.csv").open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        total_poses += len(rows)
    assert total_poses == 600
    print(f"  Retained rigid-body docking ensemble: {total_poses} poses (200 x 3 models)")

    with (s9_dir / "refinement_comparison.csv").open(encoding="utf-8-sig") as f:
        ref_rows = list(csv.DictReader(f))
    r001_pas = next(r for r in ref_rows if r["run"] == "run_rank001" and r["class"] == "best_pas")
    print(
        f"  Preferred model R001 PAS: PAS contacts {r001_pas['rb_PAS']} -> {r001_pas['ref_PAS']}, "
        f"BSA={float(r001_pas['ref_BSA']):.2f} A^2, HADDOCK score={float(r001_pas['ref_score']):.3f}, "
        f"motif-site dist={float(r001_pas['ref_motif']):.2f} A"
    )
    assert int(r001_pas["rb_PAS"]) == 23 and int(r001_pas["ref_PAS"]) == 20
    assert abs(float(r001_pas["ref_BSA"]) - 2173.03) < 0.05
    assert abs(float(r001_pas["ref_score"]) - (-113.459)) < 0.01

    print("=== [Fig. 5A, Fig. S11 & Table S2] Recomputing <=4.5 A interface residues from refined PDBs ===")
    s10_dir = DATA_DIR / "figS11_and_tableS2_interface"
    with (s10_dir / "Table_refined_interface_residues.csv").open(encoding="utf-8-sig") as f:
        expected_iface = {r["pose"]: r for r in csv.DictReader(f)}

    for label, pdb_name in REFINED_RUNS:
        atoms = load_heavy_atoms(STRUCT_DIR / pdb_name)
        dgc = [a for a in atoms if a[0] in "AB"]
        vpsr = [a for a in atoms if a[0] in "CD"]
        dc = np.array([a[3] for a in dgc])
        vc = np.array([a[3] for a in vpsr])
        dist2 = ((dc[:, None, :] - vc[None, :, :]) ** 2).sum(axis=2)
        di = np.where(dist2.min(axis=1) <= 4.5 ** 2)[0]
        vi = np.where(dist2.min(axis=0) <= 4.5 ** 2)[0]
        dr = sorted({f"{dgc[i][0]}:{dgc[i][2]}{dgc[i][1]}" for i in di})
        vr = sorted({f"{vpsr[i][0]}:{vpsr[i][2]}{vpsr[i][1]}" for i in vi})
        exp = expected_iface[label]
        assert len(dr) == int(exp["dgc137_residue_count"]), f"{label} Dgc137 count mismatch"
        assert len(vr) == int(exp["vpsr_residue_count"]), f"{label} VpsR count mismatch"
        assert "; ".join(dr) == exp["dgc137_interface_residues"].strip(), f"{label} Dgc137 residue list mismatch"
        assert "; ".join(vr) == exp["vpsr_interface_residues"].strip(), f"{label} VpsR residue list mismatch"
        print(f"  {label:9s}: verified {len(dr):2d} Dgc137 / {len(vr):2d} VpsR interface residues (100% match to PDB)")

    with (s10_dir / "rank001_displayed_polar_contacts.csv").open(encoding="utf-8-sig") as f:
        polar = list(csv.DictReader(f))
    assert len(polar) == 5
    print(f"  Displayed polar contacts in Fig. 5A / Fig. S11B: {len(polar)} verified")

    print("=== [Fig. S12] Duplicate 5-ns MD trajectories of refined rank001 best-PAS ===")
    s11_dir = DATA_DIR / "figS12_rank001_complex_md"
    for rep, exp_c, exp_hb in (("rep1", 944.52, 10.25), ("rep2", 1157.24, 7.19)):
        ic = load_xvg(s11_dir / rep / "iface_contacts.xvg")
        hb = load_xvg(s11_dir / rep / "iface_hb.xvg")
        mean_c = float(ic[ic[:, 0] >= 4.0, 1].mean())
        mean_hb = float(hb[hb[:, 0] >= 4.0, 1].mean())
        print(f"  {rep}: final 1-ns mean contacts = {mean_c:.2f} (n={int((ic[:,0]>=4.0).sum())}), mean H-bonds = {mean_hb:.2f} (n={int((hb[:,0]>=4.0).sum())})")
        assert abs(mean_c - exp_c) < 0.05
        assert abs(mean_hb - exp_hb) < 0.05

    return {"status": "PASS"}


def plot_figures(out_dir: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir.mkdir(parents=True, exist_ok=True)

    # Figure S9
    s8_dir = DATA_DIR / "figS9_dgc137_md_prescreening"
    fig, axs = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    specs = [
        ("Backbone_AB_rmsd_cluster.xvg", "Dimer backbone RMSD (nm)"),
        ("PAS2_Backbone_rmsd_cluster.xvg", "PAS RMSD (nm)"),
        ("GGDEF2_Backbone_rmsd_cluster.xvg", "GGDEF RMSD (nm)"),
    ]
    for ax, (fn, ylabel) in zip(axs.flat[:3], specs):
        for rank, color in COLORS.items():
            arr = load_xvg(s8_dir / rank / fn)
            ax.plot(arr[:, 0], arr[:, 1], lw=1.4, color=color, label=rank)
        ax.set(xlabel="Time (ns)", ylabel=ylabel, ylim=(0, 1))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.25)
    ax = axs.flat[3]
    for rank, color in COLORS.items():
        arr = load_xvg(s8_dir / rank / "AB_contacts.xvg")
        ax.plot(arr[:, 0], 100.0 * arr[:, 1] / arr[0, 1], lw=1.4, color=color, label=rank)
    ax.axhline(100.0, color="#666666", ls="--", lw=0.8)
    ax.set(xlabel="Time (ns)", ylabel="A–B interface contacts (% initial)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=0.25)
    axs.flat[0].legend(frameon=False, ncol=3)
    for idx, axis in enumerate(axs.flat):
        axis.set_title(chr(97 + idx), loc="left", fontweight="bold")
    fig.savefig(out_dir / "Figure_S9_Dgc137_MD_prescreening.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # Figure S10
    s9_dir = DATA_DIR / "figS10_docking_and_refinement"
    fig, axs = plt.subplots(1, 3, figsize=(15.2, 4.8), constrained_layout=True)
    ax = axs[0]
    for rank, color in COLORS.items():
        with (s9_dir / f"{rank}_geometry.csv").open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        xs = [float(r["motif219_223_to_site350_365_min"]) for r in rows]
        ys = [int(r["pas_contact_res"]) for r in rows]
        ax.scatter(xs, ys, s=20, alpha=0.72, color=color, marker=MARKERS[rank],
                   edgecolors="#666666", linewidths=0.25, label=f"{rank} (n=200)")
    with (s9_dir / "selected_docking_poses.csv").open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            if r["class"] in ("best_pas", "best_site"):
                rk = r["run"].replace("run_", "")
                ax.scatter(float(r["motif_to_site_min_A"]), int(r["pas_contact_res"]),
                           s=85, facecolors="none", edgecolors=COLORS[rk],
                           marker=MARKERS[rk], lw=1.7, zorder=4)
    ax.axvline(25, color="#555555", ls="--", lw=0.9)
    ax.axhline(5, color="#555555", ls="--", lw=0.9)
    ax.set(xlabel="Motif–site minimum distance (Å)", ylabel="PAS-contacting residues",
           title="a  Rigid-body docking landscape")
    ax.legend(frameon=False, fontsize=8)

    with (s9_dir / "refinement_comparison.csv").open(encoding="utf-8-sig") as f:
        ref_rows = list(csv.DictReader(f))
    for r in ref_rows:
        rk = r["run"].replace("run_", "")
        r["_rank"] = rk
        r["_label"] = f"{rk.replace('rank', 'R')} {'PAS' if r['class'] == 'best_pas' else 'site'}"
    ref_rows.sort(key=lambda r: POSE_ORDER.index(r["_label"]))

    ax = axs[1]
    xs = np.arange(len(ref_rows))
    for i, r in enumerate(ref_rows):
        ax.plot([i, i], [int(r["rb_PAS"]), int(r["ref_PAS"])], color="#A0A0A0", lw=1.2, zorder=1)
    ax.scatter(xs, [int(r["rb_PAS"]) for r in ref_rows], s=42, color="white", edgecolor="#666666", label="Rigid-body", zorder=2)
    ax.scatter(xs, [int(r["ref_PAS"]) for r in ref_rows], s=50,
               color=[COLORS[r["_rank"]] for r in ref_rows], edgecolor="#333333", label="Refined", zorder=3)
    ax.set(xlabel="Representative", ylabel="PAS-contacting residues", title="b  PAS contacts retained after refinement")
    ax.set_xticks(xs, [r["_label"] for r in ref_rows], rotation=35, ha="right")
    ax.legend(frameon=False, fontsize=8)

    ax = axs[2]
    for r in ref_rows:
        main = r["_label"] == "R001 PAS"
        bsa = float(r["ref_BSA"])
        sc = float(r["ref_score"])
        ax.scatter(bsa, sc, s=150 if main else 65, color=COLORS[r["_rank"]],
                   edgecolor="black" if main else "white", lw=1.4 if main else 0.6, zorder=3)
        ax.annotate(r["_label"], (bsa, sc), xytext=(4, 4), textcoords="offset points", fontsize=8)
    ax.set(xlabel="Buried surface area (Å²)", ylabel="HADDOCK score", title="c  Refined interface ranking")
    for axis in axs:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(alpha=0.22)
    fig.savefig(out_dir / "Figure_S10_docking_and_refinement.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # Figure S12
    s11_dir = DATA_DIR / "figS12_rank001_complex_md"
    fig, axs = plt.subplots(1, 3, figsize=(15.2, 4.6), constrained_layout=True)
    rep_style = {"rep1": ("#F5CCBC", "-"), "rep2": ("#9A9AB9", "--")}
    chain_ls = {"A": "-", "B": "--", "C": "-.", "D": ":"}
    ax = axs[0]
    for rep, (color, _) in rep_style.items():
        for chain, ls in chain_ls.items():
            arr = load_xvg(s11_dir / rep / f"rmsd_Chain{chain}.xvg")
            ax.plot(arr[:, 0], arr[:, 1], color=color, ls=ls, lw=1.15, alpha=0.9, label=f"{rep} chain {chain}")
    ax.set(xlabel="Time (ns)", ylabel="Cα RMSD (nm)", title="a  Chain-resolved structural stability")
    ax.legend(frameon=False, ncol=2, fontsize=7)
    for axis, (fn, ylabel, title) in zip(
        axs[1:],
        [
            ("iface_contacts.xvg", "Interprotein atomic contacts (<0.45 nm)", "b  Dgc137–VpsR interface contacts"),
            ("iface_hb.xvg", "Interprotein hydrogen bonds", "c  Interface hydrogen bonds"),
        ],
    ):
        for rep, (color, ls) in rep_style.items():
            arr = load_xvg(s11_dir / rep / fn)
            axis.plot(arr[:, 0], arr[:, 1], color=color, ls=ls, lw=1.35, label=rep)
        axis.set(xlabel="Time (ns)", ylabel=ylabel, title=title)
        axis.legend(frameon=False)
    for axis in axs:
        axis.axvspan(4.0, 5.0, color="#777777", alpha=0.08, zorder=0)
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(alpha=0.22)
    fig.savefig(out_dir / "Figure_S12_rank001_MD_stability.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Generated verification PDFs in {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify and reproduce docking/MD analyses for Figures 5A, S8–S11, and Table S3.")
    parser.add_argument("--plot", action="store_true", help="Also generate verification PDF figures via matplotlib.")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "reproduced_docking_md", help="Output directory when --plot is enabled.")
    args = parser.parse_args()
    verify_all()
    if args.plot:
        plot_figures(args.out_dir)


if __name__ == "__main__":
    main()
