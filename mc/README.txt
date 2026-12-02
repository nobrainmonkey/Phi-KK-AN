Reduced phi -> K+K- embedding MC, Run 19 AuAu 200 GeV UPC (SL23e)
Made 2026-10-28 with ~/EmbeddingAudit/Claude/ReduceMC (reduce.C, check.C, reduce.sbatch),
Slurm jobs 56784219 (pT 0-0.15) and 56784643 (pT 0-1).

FORMAT
  Same as the original UPCDst: TTree mUPCTree, branch mUPCEvent (StUPCEvent). Read it with the same
  UPC library as the original files (it needs StUPCMCEvent, StUPCMCTrack, StUPCMCVertex).
  The files hold only the tree (no HistList).

FILES  (samples are never mixed; _0, _1, ... are consecutive pieces of one sample)
  file                            events     size   gen pT  sigma_z  sample
  rcf_pT0to1_vz18p6_0.root       2984500   1484 MB  0-1     18.6 cm  RCF production (phi_kk_sl23_pt_0_1_0, _1)
  rcf_pT0to1_vz18p6_1.root       2779000   1381 MB  0-1     18.6 cm  RCF production (phi_kk_sl23_pt_0_1_0, _1)
  osc_pT0to1_vz18p6_0.root       2997000   1515 MB  0-1     18.6 cm  OSC production, job 56699692
  osc_pT0to1_vz18p6_1.root       2964000   1500 MB  0-1     18.6 cm  OSC production, job 56699692
  osc_pT0to1_vz18p6_2.root       2958000   1496 MB  0-1     18.6 cm  OSC production, job 56699692
  rcf_pT0to0p15_vz18p6_0.root    2982750   1258 MB  0-0.15  18.6 cm  RCF production (phi_kk_sl23_pt_0_0p15_0, _1)
  rcf_pT0to0p15_vz18p6_1.root    2983000   1260 MB  0-0.15  18.6 cm  RCF production (phi_kk_sl23_pt_0_0p15_0, _1)
  osc_pT0to0p15_vz18p6_0.root    2979000   1288 MB  0-0.15  18.6 cm  OSC production, job 56699689
  osc_pT0to0p15_vz18p6_1.root    2949000   1277 MB  0-0.15  18.6 cm  OSC production, job 56699689
  osc_pT0to0p15_vz18p6_2.root    2940000   1274 MB  0-0.15  18.6 cm  OSC production, job 56699689
  osc_pT0to0p15_vz40_0.root      3600000   1557 MB  0-0.15    40 cm  OSC production, job 56726361
  osc_pT0to0p15_vz40_1.root      3600000   1563 MB  0-0.15    40 cm  OSC production, job 56726361
  osc_pT0to0p15_vz40_2.root      3600000   1559 MB  0-0.15    40 cm  OSC production, job 56726361
  osc_pT0to0p15_vz40_3.root      3600000   1561 MB  0-0.15    40 cm  OSC production, job 56726361
  osc_pT0to0p15_vz40_4.root      3369000   1458 MB  0-0.15    40 cm  OSC production, job 56726361
  total                          47285250  21432 MB

  Generator (all samples): pair pT uniform in the range given (GeV/c), pair y uniform in [-0.55, 0.55],
  vertex Gaussian around (-0.33, -0.36, -5.45) cm with sigma_x,y = 0.1 cm and sigma_z as given.

WHAT IS KEPT  (identical to the original; every file was compared with its inputs event by event)
  - every event, also the ones with nothing reconstructed (efficiency denominator)
  - all event-level information: trigger IDs, lastDSM, ZDC/BBC/VPD, run/event/fill/bunch crossing,
    magnetic field, nGlobTracks, nPrimTracks, nPrimVertices, TOF and BEMC multiplicity
  - every reco vertex (position, errors, nPrimaryTracks, nTracksUsed, truth IDs), TOF hits, BEMC clusters
  - every reco track, with all its fields including idTruth, qaTruth, idParentVx
  - the MC event header

WHAT IS DROPPED
  - all MC tracks except the generated ones (the K+ and K-: tracks with no parent), i.e. the GEANT
    secondaries; and the MC vertices nobody uses. Kept MC vertices: start, stop and intermediate vertex
    of each kaon, and every MC vertex a reco vertex points to.

LINKS  (re-indexed)
  reco track <-> MC kaon (StUPCTrack::getMCTrack, StUPCMCTrack::getRecoTrack), reco vertex -> MC vertex,
  MC track -> its vertices, MC vertex -> parent track. A link to a dropped MC object returns null.

ORIGIN OF A RECO TRACK  (from the kept raw idTruth; verified on every reco track of every file, 0 wrong)
  getMCTrack() != 0     reco kaon, matched to a generated kaon
  idTruth == 65535      zero-bias track (real hits only)
  idTruth >= 10000      zero-bias track with a few hits of an MC particle that is not in the MC list
  any other idTruth     kaon secondary (decay or hadronic interaction); its MC track is dropped

NOTE
  The original UPCDst already does not store vertices with more than 4 primary tracks (nor their
  tracks). nPrimVertices counts all vertices, so nPrimVertices > getNumberOfVertices() flags such events.

The original inputs of each file are listed in inputs.txt.
