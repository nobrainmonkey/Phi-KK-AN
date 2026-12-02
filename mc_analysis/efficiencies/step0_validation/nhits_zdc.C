// Run from mc_analysis/efficiencies/step0_validation/:
//     root -l -b -q 'nhits_zdc.C(0)'          coherent   -> nhits_zdc_coherent.pdf/.png/.root
//     root -l -b -q 'nhits_zdc.C(1)'          incoherent -> nhits_zdc_incoherent.pdf/.png/.root
//     root -l -b -q 'nhits_zdc.C(0, true)'    MC tracks reweighted to the data in track (pT, eta) -> ..._trkw.pdf/.png/.root
//     root -l -b -q 'nhits_zdc.C(1, true)'
//
// What this macro does:
//   Compares reconstructed MC against data for K+K- pairs inside the phi mass window [1.00, 1.04] GeV/c^2:
//     - Row 1 (pads  1- 4): K+ and K- together  (nHitsFit, nHits dE/dx, track pT, track eta)
//     - Row 2 (pads  5- 8): K+ tracks only      (nHitsFit, nHits dE/dx, track pT, track eta)
//     - Row 3 (pads  9-12): K- tracks only      (nHitsFit, nHits dE/dx, track pT, track eta)
//     - Row 4 (pads 13-15): Event ZDC rates     (Coincidence, East, West)
//     - Pad 16:             2D track weight map  data / MC in (track pT, track eta)
//
// Why `reweight = true` exists:
//   Track hit counts depend on track pT and eta. Because the MC was generated flat in pair pT and y,
//   its track (pT, eta) distribution differs from data. Setting `reweight = true` reweights each MC
//   track by data/MC in (track pT, eta) so we can check whether hit counts agree at the same kinematics.
//   Event-level ZDC histograms always use only the event weight `w`.
//
// Keep in mind when comparing data vs. MC:
//   - Data has ~10% background in the mass window and PID cuts; truth-matched MC has neither.
//   - In "K+ and K-" plots, both kaons from a pair are filled as independent entries.

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>

void nhits_zdc(int wantedSample = 0, bool reweight = false)
{
    // ---------------------------------------------------------------------------------
    // 1. Sample name and output filename tag
    // ---------------------------------------------------------------------------------
    const char *sampleName = "";
    if (wantedSample == 0)
    {
        sampleName = "coherent";
    }
    else
    {
        sampleName = "incoherent";
    }

    const char *tag = "";
    if (reweight)
    {
        tag = "_trkw";
    }

    // ---------------------------------------------------------------------------------
    // 2. Analysis cuts (same as ../minitree/minitree_skimmer.C)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5.0;       // cm
    const double vzHalfWidth = 45.0;    // cm  ->  |vz + 5| <= 45 cm
    const double vrMax = 5.0;           // cm  ->  sqrt(vx^2 + vy^2) <= 5 cm
    const int nHitsFitMin = 21;         // data nhits >= 20 corresponds to nHitsFit >= 21
    const double pairYMax = 0.5;        // |pair y| < 0.5
    const double windowLow = 1.00;      // GeV/c^2 (phi mass window low edge)
    const double windowHigh = 1.04;     // GeV/c^2 (phi mass window high edge)
    const double cohPairPtMax = 0.1;    // GeV/c   (coherent pair pT cut)
    const double incPairPtMin = 0.3;    // GeV/c   (incoherent pair pT low cut)
    const double incPairPtMax = 0.9;    // GeV/c   (incoherent pair pT high cut)

    // ---------------------------------------------------------------------------------
    // 3. Book Data and MC histograms (cloned from hist_<sample>.root to match binning)
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open(Form("../../../data_analysis/hist_%s.root", sampleName));
    gROOT->cd(); // keep cloned histograms in memory

    // --- DATA histograms ---
    // Row 1: Both charges (K+ and K-)
    TH1D *hData_all_nhitsFit  = (TH1D *)dataFile->Get("uls_kaon_nhits_fit")->Clone("data_kaon_nhits_fit");
    TH1D *hData_all_nhitsDEdx = (TH1D *)dataFile->Get("uls_kaon_nhits_dedx")->Clone("data_kaon_nhits_dedx");
    TH1D *hData_all_pt        = (TH1D *)dataFile->Get("uls_kaon_pt")->Clone("data_kaon_pt");
    TH1D *hData_all_eta       = (TH1D *)dataFile->Get("uls_kaon_eta")->Clone("data_kaon_eta");

    // Row 2: K+ only
    TH1D *hData_kp_nhitsFit   = (TH1D *)dataFile->Get("uls_kaon_nhits_fit")->Clone("data_kplus_nhits_fit");
    TH1D *hData_kp_nhitsDEdx  = (TH1D *)dataFile->Get("uls_kaon_nhits_dedx")->Clone("data_kplus_nhits_dedx");
    TH1D *hData_kp_pt         = (TH1D *)dataFile->Get("uls_kaon_pt")->Clone("data_kplus_pt");
    TH1D *hData_kp_eta        = (TH1D *)dataFile->Get("uls_kaon_eta")->Clone("data_kplus_eta");

    // Row 3: K- only
    TH1D *hData_km_nhitsFit   = (TH1D *)dataFile->Get("uls_kaon_nhits_fit")->Clone("data_kminus_nhits_fit");
    TH1D *hData_km_nhitsDEdx  = (TH1D *)dataFile->Get("uls_kaon_nhits_dedx")->Clone("data_kminus_nhits_dedx");
    TH1D *hData_km_pt         = (TH1D *)dataFile->Get("uls_kaon_pt")->Clone("data_kminus_pt");
    TH1D *hData_km_eta        = (TH1D *)dataFile->Get("uls_kaon_eta")->Clone("data_kminus_eta");

    // Row 4: ZDC rates (these 3 histograms in hist_<sample>.root ALREADY hold the final data!)
    TH1D *hData_zdcRate       = (TH1D *)dataFile->Get("uls_zdc_rate")->Clone("data_zdc_rate");
    TH1D *hData_zdcEastRate   = (TH1D *)dataFile->Get("uls_zdc_east_rate")->Clone("data_zdc_east_rate");
    TH1D *hData_zdcWestRate   = (TH1D *)dataFile->Get("uls_zdc_west_rate")->Clone("data_zdc_west_rate");

    // --- MC histograms (cloned with identical binning) ---
    TH1D *hMC_all_nhitsFit    = (TH1D *)hData_all_nhitsFit->Clone("mc_kaon_nhits_fit");
    TH1D *hMC_all_nhitsDEdx   = (TH1D *)hData_all_nhitsDEdx->Clone("mc_kaon_nhits_dedx");
    TH1D *hMC_all_pt          = (TH1D *)hData_all_pt->Clone("mc_kaon_pt");
    TH1D *hMC_all_eta         = (TH1D *)hData_all_eta->Clone("mc_kaon_eta");

    TH1D *hMC_kp_nhitsFit     = (TH1D *)hData_kp_nhitsFit->Clone("mc_kplus_nhits_fit");
    TH1D *hMC_kp_nhitsDEdx    = (TH1D *)hData_kp_nhitsDEdx->Clone("mc_kplus_nhits_dedx");
    TH1D *hMC_kp_pt           = (TH1D *)hData_kp_pt->Clone("mc_kplus_pt");
    TH1D *hMC_kp_eta          = (TH1D *)hData_kp_eta->Clone("mc_kplus_eta");

    TH1D *hMC_km_nhitsFit     = (TH1D *)hData_km_nhitsFit->Clone("mc_kminus_nhits_fit");
    TH1D *hMC_km_nhitsDEdx    = (TH1D *)hData_km_nhitsDEdx->Clone("mc_kminus_nhits_dedx");
    TH1D *hMC_km_pt           = (TH1D *)hData_km_pt->Clone("mc_kminus_pt");
    TH1D *hMC_km_eta          = (TH1D *)hData_km_eta->Clone("mc_kminus_eta");

    TH1D *hMC_zdcRate         = (TH1D *)hData_zdcRate->Clone("mc_zdc_rate");
    TH1D *hMC_zdcEastRate     = (TH1D *)hData_zdcEastRate->Clone("mc_zdc_east_rate");
    TH1D *hMC_zdcWestRate     = (TH1D *)hData_zdcWestRate->Clone("mc_zdc_west_rate");

    // Put the 15 histograms in an ordered list (used to clear them now, and to plot/save them at the end)
    const int nPlots = 15;
    TH1D *data[nPlots] = {
        hData_all_nhitsFit, hData_all_nhitsDEdx, hData_all_pt, hData_all_eta, // 0..3:   K+ and K-
        hData_kp_nhitsFit,  hData_kp_nhitsDEdx,  hData_kp_pt,  hData_kp_eta,  // 4..7:   K+
        hData_km_nhitsFit,  hData_km_nhitsDEdx,  hData_km_pt,  hData_km_eta,  // 8..11:  K-
        hData_zdcRate,      hData_zdcEastRate,   hData_zdcWestRate            // 12..14: ZDC
    };
    TH1D *mc[nPlots] = {
        hMC_all_nhitsFit,   hMC_all_nhitsDEdx,   hMC_all_pt,   hMC_all_eta,   // 0..3:   K+ and K-
        hMC_kp_nhitsFit,    hMC_kp_nhitsDEdx,    hMC_kp_pt,    hMC_kp_eta,    // 4..7:   K+
        hMC_km_nhitsFit,    hMC_km_nhitsDEdx,    hMC_km_pt,    hMC_km_eta,    // 8..11:  K-
        hMC_zdcRate,        hMC_zdcEastRate,     hMC_zdcWestRate              // 12..14: ZDC
    };

    // Empty all 15 MC histograms, and empty the 12 track DATA histograms (0..11) so we can refill
    // them by charge from the data tree below. Leave ZDC data histograms (12..14) untouched!
    for (int p = 0; p < nPlots; p++)
    {
        mc[p]->Reset();
        if (mc[p]->GetSumw2N() == 0) mc[p]->Sumw2();

        if (p < 12)
        {
            data[p]->Reset();
            if (data[p]->GetSumw2N() == 0) data[p]->Sumw2();
        }
    }

    // ---------------------------------------------------------------------------------
    // 4. Book 2D (track pT, track eta) histograms for track reweighting
    //    (Coarse bins because data has ~88 coherent tracks and ~483 incoherent tracks)
    // ---------------------------------------------------------------------------------
    const int nEtaCells = 6;
    double etaEdges[nEtaCells + 1] = {-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5};

    const int nPtCellsCoherent = 3;
    double ptEdgesCoherent[nPtCellsCoherent + 1] = {0.0, 0.115, 0.135, 0.30};

    const int nPtCellsIncoherent = 6;
    double ptEdgesIncoherent[nPtCellsIncoherent + 1] = {0.0, 0.2, 0.27, 0.34, 0.42, 0.52, 0.80};

    int nPtCells = 0;
    double *ptEdges = nullptr;
    if (wantedSample == 0)
    {
        nPtCells = nPtCellsCoherent;
        ptEdges = ptEdgesCoherent;
    }
    else
    {
        nPtCells = nPtCellsIncoherent;
        ptEdges = ptEdgesIncoherent;
    }

    TH2D *dataTrackMap = new TH2D("data_track_pt_eta", ";track p_{T} [GeV/c];track #eta", nPtCells, ptEdges, nEtaCells, etaEdges);
    TH2D *mcTrackMap   = new TH2D("mc_track_pt_eta",   ";track p_{T} [GeV/c];track #eta", nPtCells, ptEdges, nEtaCells, etaEdges);
    dataTrackMap->Sumw2();
    mcTrackMap->Sumw2();

    // ---------------------------------------------------------------------------------
    // 5. Loop over DATA pairs in the phi mass window and fill track histograms
    // ---------------------------------------------------------------------------------
    TFile *dataSkim = TFile::Open(Form("../../../data_analysis/intime_%s.root", sampleName));
    TTree *dataTree = (TTree *)dataSkim->Get("uls");

    Double_t dataW;
    Int_t dataInWindow;
    Double_t dataPt[2], dataEta[2];
    Int_t dataCharge[2], dataNHitsFit[2], dataNHitsDEdx[2];

    dataTree->SetBranchAddress("w", &dataW);
    dataTree->SetBranchAddress("in_window", &dataInWindow);

    dataTree->SetBranchAddress("kaon1_pt", &dataPt[0]);
    dataTree->SetBranchAddress("kaon1_eta", &dataEta[0]);
    dataTree->SetBranchAddress("kaon1_charge", &dataCharge[0]);
    dataTree->SetBranchAddress("kaon1_nhits_fit", &dataNHitsFit[0]);
    dataTree->SetBranchAddress("kaon1_nhits_dedx", &dataNHitsDEdx[0]);

    dataTree->SetBranchAddress("kaon2_pt", &dataPt[1]);
    dataTree->SetBranchAddress("kaon2_eta", &dataEta[1]);
    dataTree->SetBranchAddress("kaon2_charge", &dataCharge[1]);
    dataTree->SetBranchAddress("kaon2_nhits_fit", &dataNHitsFit[1]);
    dataTree->SetBranchAddress("kaon2_nhits_dedx", &dataNHitsDEdx[1]);

    Long64_t nDataEntries = dataTree->GetEntries();
    for (Long64_t i = 0; i < nDataEntries; i++)
    {
        dataTree->GetEntry(i);
        if (dataInWindow != 1) continue; // keep only pairs inside [1.00, 1.04] GeV/c^2

        for (int track = 0; track < 2; track++)
        {
            // Fill "both charges" histograms
            hData_all_nhitsFit->Fill(dataNHitsFit[track], dataW);
            hData_all_nhitsDEdx->Fill(dataNHitsDEdx[track], dataW);
            hData_all_pt->Fill(dataPt[track], dataW);
            hData_all_eta->Fill(dataEta[track], dataW);

            // Fill K+ or K- histograms according to track charge
            if (dataCharge[track] > 0)
            {
                hData_kp_nhitsFit->Fill(dataNHitsFit[track], dataW);
                hData_kp_nhitsDEdx->Fill(dataNHitsDEdx[track], dataW);
                hData_kp_pt->Fill(dataPt[track], dataW);
                hData_kp_eta->Fill(dataEta[track], dataW);
            }
            else
            {
                hData_km_nhitsFit->Fill(dataNHitsFit[track], dataW);
                hData_km_nhitsDEdx->Fill(dataNHitsDEdx[track], dataW);
                hData_km_pt->Fill(dataPt[track], dataW);
                hData_km_eta->Fill(dataEta[track], dataW);
            }

            // Fill 2D data track (pT, eta) map
            dataTrackMap->Fill(dataPt[track], dataEta[track], dataW);
        }
    }

    // ---------------------------------------------------------------------------------
    // 6. Open MC minitree and connect branches
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");

    // Event variables
    Int_t sample, bbcEast, bbcWest, nPrimVertices, nStoredVertices, nPrimSum;
    Float_t w, zdcRate, zdcEastRate, zdcWestRate;
    // Reconstructed pair & vertex variables
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;
    Float_t rcMass, rcPt, rcY, kpVx, kpVy, kpVz;
    // Reconstructed K+ and K- track variables
    Int_t kpNHitsFit, kmNHitsFit, kpNHitsDEdx, kmNHitsDEdx;
    Float_t kpPt, kpEta, kmPt, kmEta;

    // Switch off unused branches for fast reading, then switch on only what we use
    tree->SetBranchStatus("*", 0);

    tree->SetBranchStatus("sample", 1);
    tree->SetBranchStatus("w", 1);
    tree->SetBranchStatus("zdc_rate", 1);
    tree->SetBranchStatus("zdc_east_rate", 1);
    tree->SetBranchStatus("zdc_west_rate", 1);
    tree->SetBranchStatus("bbc_east", 1);
    tree->SetBranchStatus("bbc_west", 1);
    tree->SetBranchStatus("n_prim_vertices", 1);
    tree->SetBranchStatus("n_stored_vertices", 1);
    tree->SetBranchStatus("n_prim_sum", 1);

    tree->SetBranchStatus("rc_both", 1);
    tree->SetBranchStatus("rc_same_vertex", 1);
    tree->SetBranchStatus("rc_kp_vtx_nprim", 1);
    tree->SetBranchStatus("rc_kp_vx", 1);
    tree->SetBranchStatus("rc_kp_vy", 1);
    tree->SetBranchStatus("rc_kp_vz", 1);
    tree->SetBranchStatus("rc_mass", 1);
    tree->SetBranchStatus("rc_pt", 1);
    tree->SetBranchStatus("rc_y", 1);

    tree->SetBranchStatus("rc_kp_nhits_fit", 1);
    tree->SetBranchStatus("rc_km_nhits_fit", 1);
    tree->SetBranchStatus("rc_kp_nhits_dedx", 1);
    tree->SetBranchStatus("rc_km_nhits_dedx", 1);
    tree->SetBranchStatus("rc_kp_pt", 1);
    tree->SetBranchStatus("rc_kp_eta", 1);
    tree->SetBranchStatus("rc_km_pt", 1);
    tree->SetBranchStatus("rc_km_eta", 1);

    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("zdc_east_rate", &zdcEastRate);
    tree->SetBranchAddress("zdc_west_rate", &zdcWestRate);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);

    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &kpVtxNPrim);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);

    tree->SetBranchAddress("rc_kp_nhits_fit", &kpNHitsFit);
    tree->SetBranchAddress("rc_km_nhits_fit", &kmNHitsFit);
    tree->SetBranchAddress("rc_kp_nhits_dedx", &kpNHitsDEdx);
    tree->SetBranchAddress("rc_km_nhits_dedx", &kmNHitsDEdx);
    tree->SetBranchAddress("rc_kp_pt", &kpPt);
    tree->SetBranchAddress("rc_kp_eta", &kpEta);
    tree->SetBranchAddress("rc_km_pt", &kmPt);
    tree->SetBranchAddress("rc_km_eta", &kmEta);

    // ---------------------------------------------------------------------------------
    // 7. First MC loop: build MC track (pT, eta) map and compute track weights = data / MC
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != wantedSample) continue;

        bool passBoth       = (rcBoth == 1);
        bool passSameVertex = (rcSameVertex == 1);
        bool passVertexMult = (kpVtxNPrim == 2);
        bool passNPrim      = (nPrimSum == 2 && nPrimVertices == nStoredVertices);
        bool passBbc        = (bbcEast == 0 && bbcWest == 0);
        bool passHits       = (kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin);
        bool passVz         = (std::abs(kpVz - vzCentre) <= vzHalfWidth);
        bool passVr         = (std::hypot(kpVx, kpVy) <= vrMax);
        bool passY          = (std::abs(rcY) < pairYMax);
        bool passMass       = (rcMass > windowLow && rcMass < windowHigh);
        bool passPt         = false;
        if (wantedSample == 0) passPt = (rcPt <= cohPairPtMax);
        if (wantedSample == 1) passPt = (rcPt > incPairPtMin && rcPt < incPairPtMax);

        if (!passBoth || !passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr || !passY || !passMass || !passPt) continue;

        mcTrackMap->Fill(kpPt, kpEta, w);
        mcTrackMap->Fill(kmPt, kmEta, w);
    }

    // Normalize both 2D maps to unit area, then divide data / MC to get track weight per cell
    TH2D *wTrack = (TH2D *)dataTrackMap->Clone("w_track");
    wTrack->Scale(1.0 / wTrack->Integral());

    TH2D *mcShape = (TH2D *)mcTrackMap->Clone("mc_track_shape");
    mcShape->Scale(1.0 / mcShape->Integral());

    wTrack->Divide(mcShape); // cells with 0 MC entries automatically get weight 0

    // ---------------------------------------------------------------------------------
    // 8. Second MC loop: fill MC comparison histograms
    // ---------------------------------------------------------------------------------
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != wantedSample) continue;

        bool passBoth       = (rcBoth == 1);
        bool passSameVertex = (rcSameVertex == 1);
        bool passVertexMult = (kpVtxNPrim == 2);
        bool passNPrim      = (nPrimSum == 2 && nPrimVertices == nStoredVertices);
        bool passBbc        = (bbcEast == 0 && bbcWest == 0);
        bool passHits       = (kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin);
        bool passVz         = (std::abs(kpVz - vzCentre) <= vzHalfWidth);
        bool passVr         = (std::hypot(kpVx, kpVy) <= vrMax);
        bool passY          = (std::abs(rcY) < pairYMax);
        bool passMass       = (rcMass > windowLow && rcMass < windowHigh);
        bool passPt         = false;
        if (wantedSample == 0) passPt = (rcPt <= cohPairPtMax);
        if (wantedSample == 1) passPt = (rcPt > incPairPtMin && rcPt < incPairPtMax);

        if (!passBoth || !passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr || !passY || !passMass || !passPt) continue;

        // Track weights (just event weight `w`, or `w * wTrack(pT, eta)` if reweighting is on)
        double weightPlus = w;
        double weightMinus = w;
        if (reweight)
        {
            int binPlus  = wTrack->FindBin(kpPt, kpEta);
            int binMinus = wTrack->FindBin(kmPt, kmEta);
            weightPlus  = w * wTrack->GetBinContent(binPlus);
            weightMinus = w * wTrack->GetBinContent(binMinus);
        }

        // Row 1: Both charges (K+ and K-)
        hMC_all_nhitsFit->Fill(kpNHitsFit, weightPlus);
        hMC_all_nhitsFit->Fill(kmNHitsFit, weightMinus);
        hMC_all_nhitsDEdx->Fill(kpNHitsDEdx, weightPlus);
        hMC_all_nhitsDEdx->Fill(kmNHitsDEdx, weightMinus);
        hMC_all_pt->Fill(kpPt, weightPlus);
        hMC_all_pt->Fill(kmPt, weightMinus);
        hMC_all_eta->Fill(kpEta, weightPlus);
        hMC_all_eta->Fill(kmEta, weightMinus);

        // Row 2: K+ only
        hMC_kp_nhitsFit->Fill(kpNHitsFit, weightPlus);
        hMC_kp_nhitsDEdx->Fill(kpNHitsDEdx, weightPlus);
        hMC_kp_pt->Fill(kpPt, weightPlus);
        hMC_kp_eta->Fill(kpEta, weightPlus);

        // Row 3: K- only
        hMC_km_nhitsFit->Fill(kmNHitsFit, weightMinus);
        hMC_km_nhitsDEdx->Fill(kmNHitsDEdx, weightMinus);
        hMC_km_pt->Fill(kmPt, weightMinus);
        hMC_km_eta->Fill(kmEta, weightMinus);

        // Row 4: Event ZDC rates (always filled with event weight `w` only)
        hMC_zdcRate->Fill(zdcRate, w);
        hMC_zdcEastRate->Fill(zdcEastRate, w);
        hMC_zdcWestRate->Fill(zdcWestRate, w);
    }

    // ---------------------------------------------------------------------------------
    // 9. Print the 2D track weight table to the terminal
    // ---------------------------------------------------------------------------------
    printf("\n%s: track weight data / MC per (pT, eta) cell%s\n", sampleName, reweight ? "" : "   (NOT applied)");
    printf("%-18s", "eta \\ pT");
    for (int x = 1; x <= nPtCells; x++)
    {
        printf("  %.3f-%.3f", ptEdges[x - 1], ptEdges[x]);
    }
    printf("\n");

    for (int y = 1; y <= nEtaCells; y++)
    {
        printf("%5.1f to %4.1f     ", etaEdges[y - 1], etaEdges[y]);
        for (int x = 1; x <= nPtCells; x++)
        {
            printf("  %6.2f (%4.1f)", wTrack->GetBinContent(x, y), dataTrackMap->GetBinContent(x, y));
        }
        printf("\n");
    }
    printf("(in brackets: weighted data tracks in the cell)\n");

    // ---------------------------------------------------------------------------------
    // 10. Rebin histograms, scale MC area to Data, and compute shape chi2
    // ---------------------------------------------------------------------------------
    // How many fine bins to merge together before computing chi2
    int rebinCoherent[nPlots]   = {4, 4, 3, 3,   4, 4, 3, 3,   4, 4, 3, 3,   3, 3, 3};
    int rebinIncoherent[nPlots] = {4, 4, 2, 2,   4, 4, 2, 2,   4, 4, 2, 2,   1, 1, 1};

    double chi2[nPlots], prob[nPlots], meanData[nPlots], meanDataError[nPlots], meanMC[nPlots], entriesData[nPlots];
    int ndf[nPlots];

    for (int p = 0; p < nPlots; p++)
    {
        // Save means BEFORE merging bins
        meanData[p]      = data[p]->GetMean();
        meanDataError[p] = data[p]->GetMeanError();
        meanMC[p]        = mc[p]->GetMean();
        entriesData[p]   = data[p]->Integral();

        // Merge bins and scale MC so it has the exact same total yield as data (shape comparison)
        int rebinFactor = 1;
        if (wantedSample == 0) rebinFactor = rebinCoherent[p];
        if (wantedSample == 1) rebinFactor = rebinIncoherent[p];

        data[p]->Rebin(rebinFactor);
        mc[p]->Rebin(rebinFactor);
        mc[p]->Scale(data[p]->Integral() / mc[p]->Integral());

        // Compute scale factor k = sum(w^2) / sum(w) of the data.
        // Why: if a bin expects `m` weighted counts, its expected statistical variance is `m * k`.
        // Using `expected * k` instead of the observed data bin error handles 0-count data bins cleanly.
        double sumW = 0.0;
        double sumW2 = 0.0;
        for (int b = 1; b <= data[p]->GetNbinsX(); b++)
        {
            double binVal = data[p]->GetBinContent(b);
            double binErr = data[p]->GetBinError(b);
            sumW  += binVal;
            sumW2 += binErr * binErr;
        }
        double k = sumW2 / sumW;

        // Sum chi2 over all bins where MC expects at least 1 entry
        chi2[p] = 0.0;
        int nUsed = 0;
        for (int b = 1; b <= data[p]->GetNbinsX(); b++)
        {
            double expected = mc[p]->GetBinContent(b);
            if (expected < 1.0) continue;

            double difference   = data[p]->GetBinContent(b) - expected;
            double dataVariance = expected * k;
            double mcVariance   = mc[p]->GetBinError(b) * mc[p]->GetBinError(b);

            chi2[p] += (difference * difference) / (dataVariance + mcVariance);
            nUsed++;
        }

        ndf[p]  = nUsed - 1; // subtract 1 because MC area was scaled to match data
        prob[p] = TMath::Prob(chi2[p], ndf[p]);
    }

    // ---------------------------------------------------------------------------------
    // 11. Print summary table to terminal
    // ---------------------------------------------------------------------------------
    const char *plainLabel[nPlots] = {
        "nHitsFit, K+ and K-",  "nHits dE/dx, K+ and K-",  "kaon pT, K+ and K-",  "kaon eta, K+ and K-",
        "nHitsFit, K+",         "nHits dE/dx, K+",         "kaon pT, K+",         "kaon eta, K+",
        "nHitsFit, K-",         "nHits dE/dx, K-",         "kaon pT, K-",         "kaon eta, K-",
        "ZDC coincidence rate", "ZDC East rate",           "ZDC West rate"
    };

    printf("\n%s%s: reconstructed MC against data, mass-window pairs (MC scaled to the data)\n",
           sampleName, reweight ? ", MC tracks reweighted in track (pT, eta)" : "");
    printf("%-24s %8s %18s %12s %10s %8s\n", "", "data", "mean, data", "mean, MC", "chi2/ndf", "p-value");

    for (int p = 0; p < nPlots; p++)
    {
        if (p == 4 || p == 8 || p == 12) printf("\n"); // blank line between rows
        printf("%-24s %8.1f %10.3f +- %5.3f %12.3f %6.1f/%-3d %8.3f\n",
               plainLabel[p], entriesData[p], meanData[p], meanDataError[p], meanMC[p], chi2[p], ndf[p], prob[p]);
    }

    // ---------------------------------------------------------------------------------
    // 12. Draw the 4x4 canvas (pads 1-15: data vs MC, pad 16: 2D track weight map)
    // ---------------------------------------------------------------------------------
    const char *xAxisTitle[nPlots] = {
        "nHitsFit", "nHits dE/dx", "kaon p_{T} [GeV/c]", "kaon #eta",
        "nHitsFit", "nHits dE/dx", "kaon p_{T} [GeV/c]", "kaon #eta",
        "nHitsFit", "nHits dE/dx", "kaon p_{T} [GeV/c]", "kaon #eta",
        "ZDC coincidence rate [Hz]", "ZDC East rate [Hz]", "ZDC West rate [Hz]"
    };
    const char *chargeLabel[nPlots] = {
        "K^{+} and K^{-}", "K^{+} and K^{-}", "K^{+} and K^{-}", "K^{+} and K^{-}",
        "K^{+}",           "K^{+}",           "K^{+}",           "K^{+}",
        "K^{-}",           "K^{-}",           "K^{-}",           "K^{-}",
        "pairs",           "pairs",           "pairs"
    };
    bool isHitCountPlot[nPlots] = {
        true,  true,  false, false,
        true,  true,  false, false,
        true,  true,  false, false,
        false, false, false
    };
    bool isZdcPlot[nPlots] = {
        false, false, false, false,
        false, false, false, false,
        false, false, false, false,
        true,  true,  true
    };

    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");

    TCanvas *canvas = new TCanvas("canvas", "", 1900, 1700);
    canvas->Divide(4, 4);

    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.05);

    for (int p = 0; p < nPlots; p++)
    {
        canvas->cd(p + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetTopMargin(0.09);

        data[p]->SetTitle("");
        data[p]->GetXaxis()->SetTitle(xAxisTitle[p]);
        if (isZdcPlot[p])
        {
            data[p]->GetYaxis()->SetTitle("weighted pairs");
        }
        else
        {
            data[p]->GetYaxis()->SetTitle("weighted tracks");
        }

        data[p]->SetMarkerStyle(20);
        data[p]->SetMarkerSize(0.8);
        data[p]->SetLineColor(kBlack);
        data[p]->SetMinimum(0.0);
        data[p]->SetMaximum(1.8 * TMath::Max(data[p]->GetMaximum(), mc[p]->GetMaximum()));

        if (isHitCountPlot[p])
        {
            data[p]->GetXaxis()->SetRangeUser(12.5, 80.5);
        }

        mc[p]->SetLineColor(kRed);
        mc[p]->SetLineWidth(2);

        data[p]->Draw("E");
        mc[p]->Draw("HIST SAME");
        data[p]->Draw("E SAME");

        TLegend *legend = new TLegend(0.16, 0.76, 0.75, 0.89);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(data[p], "data, pileup weighted", "lp");
        if (reweight && !isZdcPlot[p])
        {
            legend->AddEntry(mc[p], "RC MC, w #times w_{track}(p_{T}, #eta)", "l");
        }
        else
        {
            legend->AddEntry(mc[p], "RC MC, weight w", "l");
        }
        legend->Draw();

        text.DrawLatex(0.13, 0.93, Form("%s, %s", sampleName, chargeLabel[p]));
        text.DrawLatex(0.40, 0.69, Form("#chi^{2}/ndf = %.1f/%d, p = %.2f", chi2[p], ndf[p], prob[p]));
    }

    // Pad 16: draw the 2D track weight map
    canvas->cd(16);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.13);
    gPad->SetTopMargin(0.09);
    wTrack->SetTitle("");
    wTrack->SetMarkerSize(1.6);
    wTrack->Draw("COLZ TEXT");
    if (reweight)
    {
        text.DrawLatex(0.13, 0.93, "track weight data / MC (applied)");
    }
    else
    {
        text.DrawLatex(0.13, 0.93, "track weight data / MC (not applied)");
    }

    canvas->Print(Form("nhits_zdc_%s%s.pdf", sampleName, tag));
    canvas->Print(Form("nhits_zdc_%s%s.png", sampleName, tag));

    // ---------------------------------------------------------------------------------
    // 13. Save all histograms and maps to output ROOT file
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("nhits_zdc_%s%s.root", sampleName, tag), "RECREATE");
    for (int p = 0; p < nPlots; p++)
    {
        data[p]->Write();
        mc[p]->Write();
    }
    dataTrackMap->Write();
    mcTrackMap->Write();
    wTrack->Write();
    out->Close();
}