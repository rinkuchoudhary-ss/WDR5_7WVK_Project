14_MMGBSA - Input
=================

gmx_MMPBSA 1.7.1 was run directly against the trajectories, topologies and
index files of stage 13, so this stage has no separate input deck.

Settings used
-------------
  model        generalised Born
  SASA         LCPO
  frames       2,000 per replicate
  temperature  298.15 K

The corresponding inputs are in:

  ..\..\13_Molecular_Dynamics\Input\MD_GPU\<system>_<replicate>.zip
      topology (topol.top), index (index.ndx), run input (.tpr)
  ..\..\13_Molecular_Dynamics\Input\system_setup\<system>.zip
      solvated and ionised starting structures

Results are in ..\Output, one folder per replicate, each holding
FINAL_RESULTS.dat (the term-by-term summary) and FINAL_RESULTS_MMPBSA.csv
(the per-frame decomposition).
