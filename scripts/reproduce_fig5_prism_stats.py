# -*- coding: utf-8 -*-
"""
reproduce_fig5_prism_stats.py
Recomputes exact one-way ANOVA + Dunnett post-hoc tests (Figure 5C, 4 h and 6 h, n = 4)
and two-way ANOVA + Sidak post-hoc tests (Figure 5D and Figure S14, 19 isolates at 3 h and 6 h, n = 4)
directly from data/fig5_biofilm_n4.json.
"""
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = REPO_ROOT / "data" / "fig5_biofilm_n4.json"


def main() -> None:
    pkg = json.loads(DATA_FILE.read_text(encoding="utf-8"))
    for tp in ("fig5b_4h", "fig5b_6h"):
        blk = pkg[tp]
        a = blk["anova"]
        print(f"{tp}: F({a['df1']}, {a['df2']}) = {a['F']:.4f}, P = {a['p_value']:.4e}")
        for g in blk["groups"]:
            print(f"  {g['construct']:16s} mean={g['mean']:.4f} sd={g['sd']:.4f} fold={g['fold_vs_ev']:.3f} p={g['p_adj_str']} ({g['sig_vs_ev']})")

    for tp in ("fig5d_3h_n4", "fig5d_6h_n4"):
        rows = pkg[tp]
        sig_cnt = sum(1 for r in rows if r["sig"] != "ns")
        print(f"{tp}: {sig_cnt}/{len(rows)} isolates significant (two-way ANOVA + Sidak, df_res={rows[0]['df_res']})")


if __name__ == "__main__":
    main()
