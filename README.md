Project 5 - complete data package
=================================

Target      : WDR5, PDB 7WVK
Prepared    : 21 December 2026
Organisation: one folder per workflow stage, each with Input\ and Output\.

Compound naming
---------------
The raw data folders use the design identifiers assigned during generation.
The project report uses the WDS report names. The two are equivalent:

  design id    report name   role
  6IQ          6IQ           7WVK native co-crystal ligand (reference)
  S115         WDS1          selected candidate 1
  S1215        WDS2          selected candidate 2
  S1285        WDS3          selected candidate 3
  S1425        WDS4          selected candidate 4
  S1594        WDS5          selected candidate 5

SilicoXplore tools used
-----------------------
  MolConv        structure format conversion and preparation
  LigandLock     pose generation and virtual screening (AutoDock Vina engine)
  SilicoScreen   graph neural-network activity classifier
  Pharmk-AI      ADMET property prediction
  SilicoTox      toxicity classification
  ANTS Docking   virtual screening (ChemPLP scoring function)
  SilicoDock     pose regeneration and final ranking
  BindingInspect protein-ligand interaction profiling (PLIP v3.0.0)

External packages used
----------------------
  REINVENT 4     de novo generative sampling
  DeepCoy        property-matched decoy generation
  ChEMBL         WDR5 actives for seeding and for the decoy benchmark
  RDKit          descriptors, 2D depictions, synthetic accessibility
  GROMACS 2024.3 molecular dynamics (CHARMM36 / TIP3P)
  gmx_MMPBSA     MM/GBSA end-point binding free energy
  gmx bar        Bennett acceptance ratio for the alchemical calculations
  LigRMSD        symmetry-aware RMSD for the self-docking check

Folder map
----------
  01_Target_Preparation       7WVK cleaning, ligand extraction, grid box
  02_LigandLock_SelfDocking   redocking of 6IQ and RMSD validation
  03_Decoy_Validation_DeepCoy DeepCoy benchmark, ROC / PR enrichment
  04_REINVENT_Generation      45,001 generated designs from the WDR5 seeds
  05_SilicoScreen             GNN activity classifier, 1,761 compounds kept
  06_PharmkAI_ADMET           ADMET prediction and property filter
  07_SilicoTox                toxicity classification
  08_LigandLock_Screening     Vina screen of the 1,761, 1,402 kept at <= -6.3
  09_ANTS_Docking             ChemPLP virtual screen of the 1,402
  10_SilicoDock               pose regeneration and scoring of the top 17
  11_Top5_Selection           final five compounds, 2D structures
  12_BindingInspect           interaction profiles of the top 5 plus 6IQ
  13_Molecular_Dynamics       6 systems x 2 replicates, setup and analysis
  14_MMGBSA                   end-point binding free energies
  15_FEP                      alchemical van der Waals decoupling
  16_Report                   the Word report

Notes
-----
* "Input" holds what was fed into that stage; "Output" holds what the stage
  produced. Where a stage's input is simply the previous stage's output, that
  file is duplicated into the Input folder so each stage stands alone.
* This package is sized for GitHub: no single file reaches 100 MB.
  To keep it there, the bulky stages are shipped as zip archives rather than
  as expanded directories. Where the original project folder held both an
  archive and its unpacked copy, only the archive is here.
* 14_MMGBSA\Input holds a README only: gmx_MMPBSA was run directly against
  the trajectories and topologies in 13_Molecular_Dynamics, with no separate
  input deck.
* 13_Molecular_Dynamics\Output\analysis_per_replicate holds one archive per
  run with the RMSD, RMSF, radius of gyration, SASA, hydrogen bond, PCA
  projection, DCCM and free-energy-landscape data. The MM/GBSA summaries that
  sat in the same directories were moved to 14_MMGBSA\Output.
* 15_FEP advanced the van der Waals lambda only (0.00 to 1.00 in 0.05 steps).
  The Coulomb, bonded, mass and restraint lambdas were held at zero and there
  is no solvent leg, so the totals are decoupling free energies, not binding
  free energies. The 6IQ reference stopped one state short, at a van der Waals
  lambda of 0.95, so its total covers 19 windows against the candidates' 20
  and is not directly comparable with them.
* GROMACS backup files (#name.1#) were not copied.
* The SilicoDock self-docking run is not included, matching the report.

Split archive
-------------
One archive exceeded GitHub's 100 MB file limit and was split into parts:

  03_Decoy_Validation_DeepCoy\Output\ants_docking_files_2612180359_4b39.zip
    .part01  95.00 MB
    .part02  34.49 MB

To rejoin it on Windows (PowerShell, run from that Output folder):

  $o=[System.IO.File]::Create("$pwd\ants_docking_files_2612180359_4b39.zip")
  foreach ($p in "ants_docking_files_2612180359_4b39.zip.part01",
                 "ants_docking_files_2612180359_4b39.zip.part02") {
      $b=[System.IO.File]::ReadAllBytes("$pwd\$p"); $o.Write($b,0,$b.Length) }
  $o.Close()

On Linux or macOS:

  cat ants_docking_files_2612180359_4b39.zip.part?? \
      > ants_docking_files_2612180359_4b39.zip
