// Run from mc_analysis/efficiencies/minitree/ after ../../weights/write_friend.C:
//     root -l -b -q make_minitree.C     -> minitree.root
// About 16 minutes (all 20 MC files).
// Short test, the first 100000 events of every file:
//     root -l -b -q 'make_minitree.C(100000, "minitree_test.root")'
//
// Flat tree "mc" with ONE ENTRY PER GENERATED PHI, also when nothing is reconstructed
// (efficiency denominator). Events with weight w = 0 (zero-bias run not in the good-run
// data) are skipped. NO analysis cut is applied here: every cut is made later, from the
// branches. A missing quantity is -999.
//
// Both sample sets are in the one tree; `sample` tells them apart. They are generated
// with different pT ranges and have their own Vz weight, so an efficiency uses one of them:
// coherent sample == 0, incoherent sample == 1.
//
// Suffix _kp is the K+, _km the K-. "rc" branches are the reco track matched to the
// generated kaon (truth matching, no PID).
//
//   event
//     sample                      0 = generated pair pT 0-0.15 (coherent), 1 = pT 0-1 (incoherent)
//     file_index, entry           MC file (index in the list "input_files") and entry in its mUPCTree
//     sigma_vz                    generated Vz width of the file [cm]
//     run, w_run_zdc, w_vz, w     from ../../weights/friend; w = w_run_zdc * w_vz is the event weight
//     zdc_rate, zdc_east_rate, zdc_west_rate    scalers of the zero-bias event [Hz]
//     bbc_east, bbc_west          bits 1 and 2 of lastDSM1; the BBC veto wants both 0
//     n_prim_vertices             all reco vertices, also the ones not stored (> 4 tracks)
//     n_stored_vertices           stored reco vertices
//     n_prim_sum                  primary tracks summed over the stored vertices
//                                 (data N_prim == 2: n_prim_sum == 2 && n_prim_vertices == n_stored_vertices)
//   generated
//     mc_vx, mc_vy, mc_vz         start vertex of the kaons [cm]
//     mc_mass, mc_pt, mc_y, mc_phi    K+K- pair
//     mc_costheta                 cos(theta) of the K+ in the pair rest frame, against the z axis
//     mc_kp_pt, mc_kp_eta, mc_kp_phi  (and mc_km_...)
//   reconstructed kaon (and the same with _km)
//     rc_kp_n_matches             reco tracks matched to the kaon; 0 = not reconstructed
//     rc_kp_pt, rc_kp_eta, rc_kp_phi, rc_kp_charge
//     rc_kp_nhits_fit             getNhitsFit(); the data cut nhits >= 20 is rc_kp_nhits_fit >= 21
//     rc_kp_nhits_dedx, rc_kp_nhits_poss, rc_kp_nhits
//     rc_kp_dca_xy, rc_kp_dca_z   [cm]
//     rc_kp_dedx, rc_kp_nsigma_kaon, rc_kp_nsigma_pion
//     rc_kp_tof                   1 if matched to TOF
//     rc_kp_qa_truth              quality of the truth match
//     rc_kp_vtx_id, rc_kp_vtx_nprim, rc_kp_vx, rc_kp_vy, rc_kp_vz   vertex of the track
//   reconstructed pair (filled only if both kaons are reconstructed)
//     rc_both                     1 if both kaons are reconstructed
//     rc_same_vertex              1 if the two reco tracks are on the same vertex
//     rc_mass, rc_pt, rc_y, rc_phi, rc_costheta
//
// A generated kaon can have more than one reco track (the same track attached to two
// vertices, or a split track). If both kaons are reconstructed, the first combination on
// one vertex is taken; if there is none, the first reco track of each kaon. With the
// N_prim == 2 cut the event has only two primary tracks, so the choice is unique.
#include "Rtypes.h" // defines R__ADD_INCLUDE_PATH / R__LOAD_LIBRARY
// clang-format off
R__ADD_INCLUDE_PATH(../../../mc/upcdst/include)
R__LOAD_LIBRARY(../../lib/libUPCDst.so)
// clang-format on

#include "TFile.h"
#include "TTree.h"
#include "TList.h"
#include "TObjString.h"
#include "TLorentzVector.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

#include "StUPCEvent.h"
#include "StUPCTrack.h"
#include "StUPCVertex.h"
#include "StUPCMCTrack.h"
#include "StUPCMCVertex.h"

void make_minitree(Long64_t maxEventsPerFile = -1, const char *output = "minitree.root")
{
    const double kaonMass = 0.493677; // GeV/c^2

    // ---------------------------------------------------------------------------------
    // MC files: first the 10 of sample 0 (pT 0-0.15), then the 10 of sample 1 (pT 0-1)
    // ---------------------------------------------------------------------------------
    const int nFiles = 20;
    const char *files[nFiles] = {
        "rcf_pT0to0p15_vz18p6_0.root", "rcf_pT0to0p15_vz18p6_1.root",
        "osc_pT0to0p15_vz18p6_0.root", "osc_pT0to0p15_vz18p6_1.root", "osc_pT0to0p15_vz18p6_2.root",
        "osc_pT0to0p15_vz40_0.root", "osc_pT0to0p15_vz40_1.root", "osc_pT0to0p15_vz40_2.root",
        "osc_pT0to0p15_vz40_3.root", "osc_pT0to0p15_vz40_4.root",
        "rcf_pT0to1_vz18p6_0.root", "rcf_pT0to1_vz18p6_1.root",
        "osc_pT0to1_vz18p6_0.root", "osc_pT0to1_vz18p6_1.root", "osc_pT0to1_vz18p6_2.root",
        "osc_pT0to1_vz40_0.root", "osc_pT0to1_vz40_1.root", "osc_pT0to1_vz40_2.root",
        "osc_pT0to1_vz40_3.root", "osc_pT0to1_vz40_4.root"};
    const float sigmaVzOfFile[nFiles] = {18.6, 18.6, 18.6, 18.6, 18.6, 40, 40, 40, 40, 40,
                                         18.6, 18.6, 18.6, 18.6, 18.6, 40, 40, 40, 40, 40}; // cm
    const int sampleOfFile[nFiles] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};

    // ---------------------------------------------------------------------------------
    // Output variables
    // ---------------------------------------------------------------------------------
    // event
    Int_t sample;
    Int_t fileIndex;
    Long64_t entry;
    Float_t sigmaVz;
    Int_t run;
    Float_t wRunZdc, wVz, w;
    Float_t zdcRate, zdcEastRate, zdcWestRate;
    Int_t bbcEast, bbcWest;
    Int_t nPrimVertices, nStoredVertices, nPrimSum;
    // generated; kaon index 0 = K+, 1 = K-
    Float_t mcVx, mcVy, mcVz;
    Float_t mcMass, mcPairPt, mcPairY, mcPairPhi, mcCosTheta;
    Float_t mcPt[2], mcEta[2], mcPhi[2];
    // reconstructed kaons
    Int_t rcNMatches[2];
    Float_t rcPt[2], rcEta[2], rcPhi[2];
    Int_t rcCharge[2];
    Int_t rcNHitsFit[2], rcNHitsDEdx[2], rcNHitsPoss[2], rcNHits[2];
    Float_t rcDcaXY[2], rcDcaZ[2];
    Float_t rcDEdx[2], rcNSigmaKaon[2], rcNSigmaPion[2];
    Int_t rcTof[2];
    Int_t rcQaTruth[2];
    Int_t rcVtxId[2], rcVtxNPrim[2];
    Float_t rcVx[2], rcVy[2], rcVz[2];
    // reconstructed pair
    Int_t rcBoth, rcSameVertex;
    Float_t rcMass, rcPairPt, rcPairY, rcPairPhi, rcCosTheta;

    // ---------------------------------------------------------------------------------
    // Output tree
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(output, "RECREATE");
    TTree *tree = new TTree("mc", "phi -> K+K- MC, one entry per generated phi, no cuts");
    tree->Branch("sample", &sample);
    tree->Branch("file_index", &fileIndex);
    tree->Branch("entry", &entry);
    tree->Branch("sigma_vz", &sigmaVz);
    tree->Branch("run", &run);
    tree->Branch("w_run_zdc", &wRunZdc);
    tree->Branch("w_vz", &wVz);
    tree->Branch("w", &w);
    tree->Branch("zdc_rate", &zdcRate);
    tree->Branch("zdc_east_rate", &zdcEastRate);
    tree->Branch("zdc_west_rate", &zdcWestRate);
    tree->Branch("bbc_east", &bbcEast);
    tree->Branch("bbc_west", &bbcWest);
    tree->Branch("n_prim_vertices", &nPrimVertices);
    tree->Branch("n_stored_vertices", &nStoredVertices);
    tree->Branch("n_prim_sum", &nPrimSum);

    tree->Branch("mc_vx", &mcVx);
    tree->Branch("mc_vy", &mcVy);
    tree->Branch("mc_vz", &mcVz);
    tree->Branch("mc_mass", &mcMass);
    tree->Branch("mc_pt", &mcPairPt);
    tree->Branch("mc_y", &mcPairY);
    tree->Branch("mc_phi", &mcPairPhi);
    tree->Branch("mc_costheta", &mcCosTheta);

    const char *kaonName[2] = {"kp", "km"}; // K+, K-
    for (int k = 0; k < 2; k++)
    {
        TString mc = Form("mc_%s_", kaonName[k]);
        TString rc = Form("rc_%s_", kaonName[k]);
        tree->Branch(mc + "pt", &mcPt[k]);
        tree->Branch(mc + "eta", &mcEta[k]);
        tree->Branch(mc + "phi", &mcPhi[k]);
        tree->Branch(rc + "n_matches", &rcNMatches[k]);
        tree->Branch(rc + "pt", &rcPt[k]);
        tree->Branch(rc + "eta", &rcEta[k]);
        tree->Branch(rc + "phi", &rcPhi[k]);
        tree->Branch(rc + "charge", &rcCharge[k]);
        tree->Branch(rc + "nhits_fit", &rcNHitsFit[k]);
        tree->Branch(rc + "nhits_dedx", &rcNHitsDEdx[k]);
        tree->Branch(rc + "nhits_poss", &rcNHitsPoss[k]);
        tree->Branch(rc + "nhits", &rcNHits[k]);
        tree->Branch(rc + "dca_xy", &rcDcaXY[k]);
        tree->Branch(rc + "dca_z", &rcDcaZ[k]);
        tree->Branch(rc + "dedx", &rcDEdx[k]);
        tree->Branch(rc + "nsigma_kaon", &rcNSigmaKaon[k]);
        tree->Branch(rc + "nsigma_pion", &rcNSigmaPion[k]);
        tree->Branch(rc + "tof", &rcTof[k]);
        tree->Branch(rc + "qa_truth", &rcQaTruth[k]);
        tree->Branch(rc + "vtx_id", &rcVtxId[k]);
        tree->Branch(rc + "vtx_nprim", &rcVtxNPrim[k]);
        tree->Branch(rc + "vx", &rcVx[k]);
        tree->Branch(rc + "vy", &rcVy[k]);
        tree->Branch(rc + "vz", &rcVz[k]);
    }

    tree->Branch("rc_both", &rcBoth);
    tree->Branch("rc_same_vertex", &rcSameVertex);
    tree->Branch("rc_mass", &rcMass);
    tree->Branch("rc_pt", &rcPairPt);
    tree->Branch("rc_y", &rcPairY);
    tree->Branch("rc_phi", &rcPairPhi);
    tree->Branch("rc_costheta", &rcCosTheta);

    // Counters for the summary, per sample.
    Long64_t nRead[2] = {0, 0}, nZeroWeight[2] = {0, 0}, nBadGenerated[2] = {0, 0}, nWritten[2] = {0, 0}, nBothWritten[2] = {0, 0};

    // ---------------------------------------------------------------------------------
    // Loop over the MC files
    // ---------------------------------------------------------------------------------
    for (int f = 0; f < nFiles; f++)
    {
        const char *fileName = files[f];

        TFile *mcFile = TFile::Open(Form("../../../mc/%s", fileName));
        TTree *upcTree = (TTree *)mcFile->Get("mUPCTree");
        upcTree->AddFriend("weights", Form("../../weights/friend/%s", fileName)); // same file name

        StUPCEvent *event = nullptr;
        upcTree->SetBranchAddress("mUPCEvent", &event);
        upcTree->SetBranchAddress("run", &run); // friend branches: plain names
        upcTree->SetBranchAddress("w_run_zdc", &wRunZdc);
        upcTree->SetBranchAddress("w_vz", &wVz);
        upcTree->SetBranchAddress("w", &w);

        Long64_t nEvents = upcTree->GetEntries();
        if (maxEventsPerFile > 0 && maxEventsPerFile < nEvents) nEvents = maxEventsPerFile;
        printf("%s: %lld events\n", fileName, nEvents);

        sample = sampleOfFile[f];
        fileIndex = f;
        sigmaVz = sigmaVzOfFile[f];

        // -----------------------------------------------------------------------------
        // Loop over the events
        // -----------------------------------------------------------------------------
        for (Long64_t i = 0; i < nEvents; i++)
        {
            upcTree->GetEntry(i); // reads the event and its weights
            nRead[sample]++;
            if (w == 0) // not in the good-run data
            {
                nZeroWeight[sample]++;
                continue;
            }
            entry = i;

            // -------------------------------------------------------------------------
            // Event
            // -------------------------------------------------------------------------
            zdcRate = event->getZDCCoincRate();
            zdcEastRate = event->getZDCEastRate();
            zdcWestRate = event->getZDCWestRate();
            bbcEast = (event->getLastDSM1() >> 1) & 1;
            bbcWest = (event->getLastDSM1() >> 2) & 1;
            nPrimVertices = event->getNPrimVertices();
            nStoredVertices = event->getNumberOfVertices();
            nPrimSum = 0;
            for (int v = 0; v < nStoredVertices; v++) nPrimSum += event->getVertex(v)->getNPrimaryTracks();

            // -------------------------------------------------------------------------
            // The two generated kaons: MC tracks without a parent. 0 = K+, 1 = K-.
            // -------------------------------------------------------------------------
            StUPCMCTrack *mcKaon[2] = {nullptr, nullptr};
            int nGenerated = 0;
            for (int t = 0; t < event->getNumberOfMCTracks(); t++)
            {
                StUPCMCTrack *mcTrack = event->getMCTrack(t);
                if (mcTrack->getParentTrack()) continue; // a secondary
                nGenerated++;
                if (mcTrack->getCharge() > 0) mcKaon[0] = mcTrack;
                if (mcTrack->getCharge() < 0) mcKaon[1] = mcTrack;
            }
            if (nGenerated != 2 || !mcKaon[0] || !mcKaon[1])
            {
                nBadGenerated[sample]++;
                continue;
            }

            // Generated vertex: start vertex of the K+.
            mcVx = mcVy = mcVz = -999;
            StUPCMCVertex *mcVertex = event->getMCVertex(mcKaon[0]->getStartVertexIndex());
            if (mcVertex)
            {
                mcVx = mcVertex->getPosX();
                mcVy = mcVertex->getPosY();
                mcVz = mcVertex->getPosZ();
            }

            // Generated kaons and pair (momentum from the TParticle base).
            TLorentzVector mcVector[2];
            for (int k = 0; k < 2; k++)
            {
                mcVector[k].SetXYZM(mcKaon[k]->Px(), mcKaon[k]->Py(), mcKaon[k]->Pz(), kaonMass);
                mcPt[k] = mcVector[k].Pt();
                mcEta[k] = mcVector[k].Eta();
                mcPhi[k] = mcVector[k].Phi();
            }
            TLorentzVector mcPair = mcVector[0] + mcVector[1];
            mcMass = mcPair.M();
            mcPairPt = mcPair.Pt();
            mcPairY = mcPair.Rapidity();
            mcPairPhi = mcPair.Phi();

            // Decay angle: K+ in the pair rest frame, against the z axis.
            TLorentzVector mcKPlusRest = mcVector[0];
            mcKPlusRest.Boost(-mcPair.BoostVector());
            mcCosTheta = mcKPlusRest.CosTheta();

            // -------------------------------------------------------------------------
            // Reco track of each generated kaon
            // -------------------------------------------------------------------------
            StUPCTrack *rcKaon[2] = {nullptr, nullptr};
            for (int k = 0; k < 2; k++)
            {
                rcNMatches[k] = mcKaon[k]->getNumberOfRecoTracks();
                if (rcNMatches[k] > 0) rcKaon[k] = mcKaon[k]->getRecoTrack(0);
            }

            // Both reconstructed: take the first combination that is on one vertex.
            bool sameVertex = false;
            if (rcKaon[0] && rcKaon[1])
            {
                for (int a = 0; a < rcNMatches[0] && !sameVertex; a++)
                {
                    for (int b = 0; b < rcNMatches[1] && !sameVertex; b++)
                    {
                        StUPCTrack *trackPlus = mcKaon[0]->getRecoTrack(a);
                        StUPCTrack *trackMinus = mcKaon[1]->getRecoTrack(b);
                        if (!trackPlus || !trackMinus) continue;
                        if (trackPlus->getVertexId() != trackMinus->getVertexId()) continue;
                        rcKaon[0] = trackPlus;
                        rcKaon[1] = trackMinus;
                        sameVertex = true;
                    }
                }
            }

            // Reco kaon quantities.
            TLorentzVector rcVector[2];
            for (int k = 0; k < 2; k++)
            {
                rcPt[k] = rcEta[k] = rcPhi[k] = -999;
                rcCharge[k] = -999;
                rcNHitsFit[k] = rcNHitsDEdx[k] = rcNHitsPoss[k] = rcNHits[k] = -999;
                rcDcaXY[k] = rcDcaZ[k] = -999;
                rcDEdx[k] = rcNSigmaKaon[k] = rcNSigmaPion[k] = -999;
                rcTof[k] = -999;
                rcQaTruth[k] = -999;
                rcVtxId[k] = rcVtxNPrim[k] = -999;
                rcVx[k] = rcVy[k] = rcVz[k] = -999;
                if (!rcKaon[k]) continue;

                rcKaon[k]->getLorentzVector(rcVector[k], kaonMass);
                rcPt[k] = rcKaon[k]->getPt();
                rcEta[k] = rcKaon[k]->getEta();
                rcPhi[k] = rcKaon[k]->getPhi();
                rcCharge[k] = rcKaon[k]->getCharge();
                rcNHitsFit[k] = rcKaon[k]->getNhitsFit();
                rcNHitsDEdx[k] = rcKaon[k]->getNhitsDEdx();
                rcNHitsPoss[k] = rcKaon[k]->getNhitsMax();
                rcNHits[k] = rcKaon[k]->getNhits();
                rcDcaXY[k] = rcKaon[k]->getDcaXY();
                rcDcaZ[k] = rcKaon[k]->getDcaZ();
                rcDEdx[k] = rcKaon[k]->getDEdxSignal();
                rcNSigmaKaon[k] = rcKaon[k]->getNSigmasTPCKaon();
                rcNSigmaPion[k] = rcKaon[k]->getNSigmasTPCPion();
                rcTof[k] = rcKaon[k]->getFlag(StUPCTrack::kTof) ? 1 : 0;
                rcQaTruth[k] = rcKaon[k]->getQaTruth();

                // Vertex of the track.
                rcVtxId[k] = rcKaon[k]->getVertexId();
                StUPCVertex *vertex = rcKaon[k]->getVertex();
                if (vertex)
                {
                    rcVtxNPrim[k] = vertex->getNPrimaryTracks();
                    rcVx[k] = vertex->getPosX();
                    rcVy[k] = vertex->getPosY();
                    rcVz[k] = vertex->getPosZ();
                }
            }

            // -------------------------------------------------------------------------
            // Reco pair: both kaons reconstructed
            // -------------------------------------------------------------------------
            rcBoth = 0;
            rcSameVertex = 0;
            rcMass = rcPairPt = rcPairY = rcPairPhi = rcCosTheta = -999;
            if (rcKaon[0] && rcKaon[1])
            {
                rcBoth = 1;
                rcSameVertex = sameVertex ? 1 : 0;
                TLorentzVector rcPair = rcVector[0] + rcVector[1];
                rcMass = rcPair.M();
                rcPairPt = rcPair.Pt();
                rcPairY = rcPair.Rapidity();
                rcPairPhi = rcPair.Phi();
                TLorentzVector rcKPlusRest = rcVector[0];
                rcKPlusRest.Boost(-rcPair.BoostVector());
                rcCosTheta = rcKPlusRest.CosTheta();
                nBothWritten[sample]++;
            }

            tree->Fill();
            nWritten[sample]++;
        }
        mcFile->Close();
    }

    // ---------------------------------------------------------------------------------
    // Write the tree and the list of input files (index = file_index)
    // ---------------------------------------------------------------------------------
    TList inputNames;
    for (int f = 0; f < nFiles; f++) inputNames.Add(new TObjString(files[f]));

    outFile->cd();
    tree->Write();
    inputNames.Write("input_files", TObject::kSingleKey);
    outFile->Close();

    for (int s = 0; s < 2; s++)
    {
        printf("sample %d: read %lld events, skipped %lld with w = 0 and %lld without a generated K+K- pair\n", s, nRead[s],
               nZeroWeight[s], nBadGenerated[s]);
        printf("          written %lld entries, %lld with both kaons reconstructed\n", nWritten[s], nBothWritten[s]);
    }
}
