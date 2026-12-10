# Mobile Element Compatibility and Dgc137–VpsR Signaling in *Vibrio*

This repository contains the comparative genomics datasets, curated alignments, phylogenetic trees, integrative HADDOCK3 docking and GROMACS molecular dynamics (MD) datasets and structural coordinates, and statistical/structural reproduction code supporting the manuscript *"Mobile element compatibility controls the retention of an island-specific signaling circuit that determines biofilm formation in Vibrio"*.

## Contents

- `data/`
  - `Table_S1_Dgc137_Comparative_Genomics.xlsx`: Multi-sheet comparative genomics census across 64,769 RefSeq complete bacterial genomes, 931 complete *Vibrio* genomes, 467 deduplicated *Vibrio* phylogeny tips, 43 non-redundant full-length *dgc137* loci, and 19-isolate biofilm measurements (`n = 4` biological replicates).
  - `dgc137_carriers_n43.json`: Structured locus and VpsR metadata for all 43 non-redundant *dgc137* carriers, including the 128-kb putative phage-plasmid contig of *V. alginolyticus* PNUSAV000706 (`GCA_049476955.1`; contig `ABYPQW010000012.1`).
  - `fig5_biofilm_n4.json`, `fig5b_exogenous_biofilm_n4.json`, and `vpsr19_interface_conservation_n4.json`: Replicate-level biofilm measurements (`n = 4`) and ANOVA/multiple-comparison test statistics for Figures 5C, 5D, and S14.
  - `pas_ggdef_n150.json`: Tip annotations for the 150-taxon PAS–GGDEF phylogeny (107 chromosomal Dgc137 L-clade proteins and 43 mobile-element Dgc137 H-clade proteins).
  - `tree_dedup_n467.json`, `fig4e_12_representative_loci.json`, and `pan_census_64769_by_order.tsv`: Representative phylogeny metadata, locus coordinates, and pan-bacterial DGC summary counts.
  - `docking_and_md/` (supporting Figure 5A, Figures S9–S12, and Table S2):
    - `figS9_dgc137_md_prescreening/{rank001,rank002,rank003}/`: Original GROMACS `.xvg` outputs (backbone RMSD, PAS RMSD, GGDEF RMSD, and chain A–B interface contacts across 5-ns prescreening MD; 12 files).
    - `figS10_docking_and_refinement/`: Rigid-body HADDOCK3 docking geometry (`rank001_geometry.csv`, `rank002_geometry.csv`, `rank003_geometry.csv`; 600 poses), selected representatives (`selected_docking_poses.csv`), and flexible-refinement summary (`refinement_comparison.csv`).
    - `figS11_and_tableS2_interface/`: Representative polar contacts (`rank001_displayed_polar_contacts.csv`), refined energy decomposition (`Table_refined_energy_components.csv`), and complete ≤4.5-Å heavy-atom interface residue lists (`Table_refined_interface_residues.csv`).
    - `figS12_rank001_complex_md/{rep1,rep2}/`: Original GROMACS `.xvg` outputs (chain-resolved Cα RMSDs, interprotein atomic contacts <0.45 nm, and interprotein hydrogen bonds across duplicate 5-ns apo trajectories of `rank001 best-PAS`; 12 files).
- `phylogeny_and_alignments/`
  - `PAS_GGDEF_n150.treefile`: Maximum-likelihood PAS–GGDEF phylogeny (107 L-clade + 43 H-clade proteins).
  - `Vibrio_n467_MLSA_rooted.newick`: Eight-locus MLSA phylogeny of 467 representative *Vibrio* genomes.
  - `Dgc137_homologs_ML.treefile` and `Dgc137_homologs_plus_TAP3B.faa`: Heterologous Dgc137 phylogeny and protein alignment.
  - `Vibrio_n19_endogenous_vpsR_ML.newick` and `Vibrio_n19_endogenous_vpsR_codon_alignment.fna`: Endogenous *vpsR* phylogeny and codon alignment across the 19 tested marine *Vibrio* isolates.
  - `PNUSAV000706_ABYPQW010000012.1.gbff`: Annotated NCBI GenBank record for the putative phage-plasmid contig `ABYPQW010000012.1`.
- `structural_models/`
  - `Dgc137_VpsR_docked_complex.pse`: PyMOL session for the integrative HADDOCK3 `rank001` best-PAS Dgc137–VpsR complex model (Figure 5A and Figure S11).
  - `input/`: Starting AlphaFold-Multimer v3 Dgc137 homodimer models (`rank001–rank003`) and *V. cholerae* 7V4E apo VpsR dimer templates (8 PDB files).
  - `docking_representatives/`: Rigid-body HADDOCK3 representative complex poses across `run_rank001–run_rank003` (17 PDB files).
  - `refined_representatives/`: Six HADDOCK3 `flexref` + `emref` refined representative complexes corresponding to Figure S10 and Table S2 (6 PDB files).
- `scripts/`
  - `reproduce_fig5_prism_stats.py`: Standalone Python script to verify ANOVA/Dunnett/Sidak summary metrics for Figures 5C, 5D, and S14.
  - `reproduce_docking_md_figS9_S12.py`: Standalone Python script to verify all docking, 4.5-Å PDB interface residue lists, and MD stability statistics for Figures 5A, S9–S12, and Table S2 (and optionally regenerate Figures S9, S10, and S12 with `--plot`).
  - `render_pymol_fig5a_figS11_interface.py`: PyMOL script to regenerate the `Dgc137_VpsR_docked_complex.pse` session, polar-contact table (≤3.6 Å, 55° criterion), and structural rendering views for Figure 5A and Figure S11.
  - `palette_morandi.py`: Shared figure color definitions.

## Quick Verification

```bash
python scripts/reproduce_fig5_prism_stats.py
python scripts/reproduce_docking_md_figS9_S12.py
python scripts/reproduce_docking_md_figS9_S12.py --plot --out-dir ./reproduced_figures
```

Requirements: Python >= 3.10, `numpy` (`matplotlib` optional for `--plot`; PyMOL required only for `render_pymol_fig5a_figS11_interface.py`).
