// Run from results/coherent/ after ./build_upcdst.sh:   root -l -b -q step01_mc_minitree.C
// About 10 minutes (the 10 MC files of the coherent sample set, 32.6 million events).
// Short test, the first 20000 events of every file:
//     root -l -b -q 'step01_mc_minitree.C(20000, "output/mc_minitree/minitree_test.root")'
//
// STEP 1. MC minitree: flat tree with ONE ENTRY PER GENERATED PHI, also when nothing is
// reconstructed (efficiency denominator). NO analysis cut is applied and there is no variation
// name: every cut is made later, from the branches, so the minitree is made once for all
// variations. A missing quantity is -999.
//
// EVERY generated event is kept, also the ones whose zero-bias event is not in the good-run
// data (run = -999). No event weight is stored: the weights are computed later (they depend on
// the cuts) and an event with run = -999 gets weight 0 there.
//
// Reads
//   mcDir + mcFiles[]        the MC files of inputs.h, tree mUPCTree (StUPCEvent)
//   lib/libUPCDst.so         reader library (upcDstLibrary of inputs.h), built by build_upcdst.sh
//   inputPhiData             zdc_rate_table: scaler reading -> zero-bias run
// Writes
//   output/mc_minitree/minitree.root   (minitreeFile of inputs.h)
//       tree "mc"            the branches listed below
//       list "input_files"   names of the MC files, index = file_index
//
// Zero-bias run: the embedding sets the run number to 1. The run of the zero-bias event is
// recovered from the scalers: (fill, ZDC East, West, coincidence rate, rounded to 1 Hz) belongs
// to exactly one run in zdc_rate_table; run = -999 if the reading is not in the table.
//
// Suffix _kp is the K+, _km the K-. "rc" branches are the reco track matched to the
// generated kaon (truth matching, no PID).
//
//   event
//     sample                      always 0 here: generated pair pT 0 - 0.15 GeV/c (mcSample of cuts.h)
//     file_index, entry           MC file (index in mcFiles and in the list "input_files") and entry in its mUPCTree
//     sigma_vz                    generated Vz width of the file [cm]
//     run                         zero-bias run from the scalers, -999 if not in the good-run data
//     fill                        RHIC fill of the zero-bias event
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
// The library has to be loaded before the macro is compiled, so its path is written here as
// plain text: it is the same as upcDstLibrary in inputs.h.
// clang-format off
R__ADD_INCLUDE_PATH(../../mc/upcdst/include)
R__LOAD_LIBRARY(lib/libUPCDst.so)
// clang-format on

#include "TFile.h"
#include "TTree.h"
#include "TList.h"
#include "TObjString.h"
#include "TLorentzVector.h"
#include "TString.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include "cuts.h"
#include "inputs.h"

#include "StUPCEvent.h"
#include "StUPCTrack.h"
#include "StUPCVertex.h"
#include "StUPCMCTrack.h"
#include "StUPCMCVertex.h"

void step01_mc_minitree(Long64_t maxEventsPerFile = -1, const char *output = minitreeFile)
{
    // Generated Vz width of every file of mcFiles [cm]: 18.6 for the vz18p6 files, 40 for the vz40 files.
    const float sigmaVzOfFile[nMcFiles] = {18.6, 18.6, 18.6, 18.6, 18.6, 40, 40, 40, 40, 40};

    // ---------------------------------------------------------------------------------
    // Scaler reading -> zero-bias run, from the all-event scaler table of the data
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open(inputPhiData, "READ");
    TTree *table = (TTree *)dataFile->Get("zdc_rate_table");
    Int_t tableRun = 0, tableFill = 0;
    Double_t tableEast = 0, tableWest = 0, tableCoinc = 0;
    table->SetBranchAddress("run_number", &tableRun);
    table->SetBranchAddress("fill_number", &tableFill);
    table->SetBranchAddress("zdc_east_rate", &tableEast);
    table->SetBranchAddress("zdc_west_rate", &tableWest);
    table->SetBranchAddress("zdc_coincidence_rate", &tableCoinc);
    // key: (fill, East, West, coincidence rate rounded to 1 Hz), value: run
    std::map<std::tuple<int, long, long, long>, int> runOfReading;
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        runOfReading[std::make_tuple(tableFill, std::lround(tableEast), std::lround(tableWest), std::lround(tableCoinc))] = tableRun;
    }
    dataFile->Close();

    // ---------------------------------------------------------------------------------
    // Output variables
    // ---------------------------------------------------------------------------------
    // event
    Int_t sample;
    Int_t fileIndex;
    Long64_t entry;
    Float_t sigmaVz;
    Int_t run, fill;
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
    gSystem->mkdir(gSystem->GetDirName(output), true);
    TFile *outFile = new TFile(output, "RECREATE");
    TTree *tree = new TTree("mc", "phi -> K+K- MC, one entry per generated phi, no cuts, no weights");
    tree->Branch("sample", &sample);
    tree->Branch("file_index", &fileIndex);
    tree->Branch("entry", &entry);
    tree->Branch("sigma_vz", &sigmaVz);
    tree->Branch("run", &run);
    tree->Branch("fill", &fill);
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

    // Counters for the summary, all files.
    Long64_t nRead = 0, nNoRun = 0, nBadGenerated = 0, nWritten = 0, nBothWritten = 0;

    // ---------------------------------------------------------------------------------
    // Loop over the MC files
    // ---------------------------------------------------------------------------------
    for (int f = 0; f < nMcFiles; f++)
    {
        TFile *mcFile = TFile::Open(Form("%s%s", mcDir, mcFiles[f]), "READ");
        TTree *upcTree = (TTree *)mcFile->Get("mUPCTree");
        StUPCEvent *event = nullptr;
        upcTree->SetBranchAddress("mUPCEvent", &event);

        Long64_t nEvents = upcTree->GetEntries();
        if (maxEventsPerFile > 0 && maxEventsPerFile < nEvents) nEvents = maxEventsPerFile;

        sample = mcSample;
        fileIndex = f;
        sigmaVz = sigmaVzOfFile[f];
        Long64_t nNoRunFile = 0; // events of this file with run = -999

        // -----------------------------------------------------------------------------
        // Loop over the events
        // -----------------------------------------------------------------------------
        for (Long64_t i = 0; i < nEvents; i++)
        {
            upcTree->GetEntry(i);
            nRead++;
            entry = i;

            // -------------------------------------------------------------------------
            // Event: scalers, zero-bias run, BBC bits, vertices
            // -------------------------------------------------------------------------
            fill = event->getFillNumber();
            zdcRate = event->getZDCCoincRate();
            zdcEastRate = event->getZDCEastRate();
            zdcWestRate = event->getZDCWestRate();

            // Zero-bias run of this scaler reading; -999 if it is not in the good-run data.
            auto reading = runOfReading.find(std::make_tuple(fill, std::lround(zdcEastRate), std::lround(zdcWestRate), std::lround(zdcRate)));
            run = -999;
            if (reading != runOfReading.end()) run = reading->second;
            if (run == -999) nNoRunFile++;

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
            // No generated K+K- pair in the event: nothing to write (this does not happen in these files).
            if (nGenerated != 2 || !mcKaon[0] || !mcKaon[1])
            {
                nBadGenerated++;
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
            // Reco track of each generated kaon: the first match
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
                nBothWritten++;
            }

            tree->Fill();
            nWritten++;
        }

        printf("%-28s %8lld events, %7lld (%.2f%%) not in the good-run data (run = -999)\n", mcFiles[f], nEvents, nNoRunFile,
               100. * nNoRunFile / nEvents);
        nNoRun += nNoRunFile;
        mcFile->Close();
    }

    // ---------------------------------------------------------------------------------
    // Write the tree and the list of input files (index = file_index)
    // ---------------------------------------------------------------------------------
    TList inputNames;
    for (int f = 0; f < nMcFiles; f++) inputNames.Add(new TObjString(mcFiles[f]));

    outFile->cd();
    tree->Write();
    inputNames.Write("input_files", TObject::kSingleKey);
    outFile->Close();

    printf("read %lld events, %lld with run = -999 (kept), %lld without a generated K+K- pair (not written)\n", nRead, nNoRun,
           nBadGenerated);
    printf("written %lld entries to %s, %lld with both kaons reconstructed\n", nWritten, output, nBothWritten);
}
