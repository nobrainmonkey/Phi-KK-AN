// Run from data_analysis/:   root -l -b -q skim_intime.C
//
// Skim of the phi -> K+ K- candidates that pass the analysis cuts, with the pileup
// (in-time) weight of every pair. One output file per analysis:
//
//     intime_coherent.root      pair pT <= 0.1 GeV/c
//     intime_incoherent.root    0.3 < pair pT < 0.9 GeV/c
//
// Each file holds
//     tree "uls"             unlike-sign pairs
//     tree "ls"              like-sign pairs (same cuts, same weight formula)
//     tree "zdc_rate_table"  copy of the all-event scaler table of the input file
//                            (run, fill, ZDC rates, n_events): the target of the MC event weight
//
// Cuts (the nominal selection of the analysis note), applied to both signs:
//     BBC veto East and West; exactly 2 primary tracks in the event; |vz + 5| <= 45 cm; vr <= 5 cm;
//     nhits >= 20 on both tracks; |pair y| < 0.5; 2 m_K < M_KK < 1.2 GeV/c^2 (the fit range)
//     coherent:    pair pT <= 0.1,       chi2_KK <= 15
//     incoherent:  0.3 < pair pT < 0.9,  chi2_KK <= 10, chi2_pipi >= 15
//   chi2_KK = sum over the two tracks of (nSigmaKaon - shift(p))^2, shift from plots/track/PID.
//   The coherent track-pT cut (both tracks pT <= 0.2 GeV/c) is NOT applied; it is stored as
//   the flag pass_track_pt (the nominal coherent yields come from fits without it).
//
// Pileup weight of a pair (plots/events/pile_up/weights/pileup_weight_vz45.root):
//     same_half = !(n_cross_cm > 0 || (n_tpc_west_only > 0 && n_tpc_east_only > 0))
//     w = same_half ? w_same_half(|vz + 5|) : 1
// See README.md for the branches.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>

void skim_intime(TString input_file = "../data/phi-kk-mudst.root")
{
    // ---------------------------------------------------------------------------------
    // Cuts
    // ---------------------------------------------------------------------------------
    const double kaonMass = 0.493677;                     // GeV/c^2
    const double massLow = 2 * kaonMass, massHigh = 1.2;  // GeV/c^2, fit range of the mass spectrum
    const double windowLow = 1.00, windowHigh = 1.04;     // GeV/c^2, phi mass window
    const double vzCentre = -5, vzHalfWidth = 45;         // cm
    const double vrMax = 5;                               // cm
    const int nHitsMin = 20;
    const double pairYMax = 0.5;
    const double trackPtMax = 0.2;                        // GeV/c, only stored as a flag
    // coherent
    const double cohPairPtMax = 0.1, cohChi2KKMax = 15;
    // incoherent
    const double incPairPtMin = 0.3, incPairPtMax = 0.9, incChi2KKMax = 10, incChi2PiPiMin = 15;

    const char *sampleName[2] = {"coherent", "incoherent"}; // sample 0, 1
    const char *signName[2] = {"uls", "ls"};                // sign 0, 1

    // ---------------------------------------------------------------------------------
    // Inputs: data file, pileup weight, kaon PID shift, run -> fill
    // ---------------------------------------------------------------------------------
    TFile *inputFile = TFile::Open(input_file, "READ");

    TFile *weightFile = TFile::Open("../plots/events/pile_up/weights/pileup_weight_vz45.root");
    TH1D *wSameHalf = (TH1D *)weightFile->Get("w_same_half");

    TFile *calibrationFile = TFile::Open("../plots/track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *nSigmaKaonShift = (TH1D *)calibrationFile->Get("hMeanNSigmaKaon");
    double shiftPMin = nSigmaKaonShift->GetBinCenter(1);
    double shiftPMax = nSigmaKaonShift->GetBinCenter(nSigmaKaonShift->GetNbinsX());

    // Fill of every run, from the all-event scaler table.
    TTree *table = (TTree *)inputFile->Get("zdc_rate_table");
    Int_t tableRun = 0, tableFill = 0;
    table->SetBranchAddress("run_number", &tableRun);
    table->SetBranchAddress("fill_number", &tableFill);
    std::map<int, int> fillOfRun;
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        fillOfRun[tableRun] = tableFill;
    }
    table->ResetBranchAddresses();

    // ---------------------------------------------------------------------------------
    // Output: one file per sample, one tree per sign, the same branches everywhere
    // ---------------------------------------------------------------------------------
    // Pair
    Double_t outMass, outPairPt, outPairY, outPairPhi;
    Double_t outW;          // pileup weight
    Int_t outSameHalf;      // 1: both tracks in one TPC half
    Double_t outVz;         // cm, kept to recompute the weight (systematics)
    Int_t outInWindow;      // 1: 1.00 < M < 1.04
    Double_t outChi2KK, outChi2PiPi;
    Int_t outPassTrackPt;   // 1: both tracks pT <= 0.2 GeV/c
    // Tracks
    Double_t outPt[2], outEta[2], outPhi[2];
    Int_t outCharge[2];
    Int_t outNHits[2];      // the nhits of the analysis cut (= nHitsFit - 1)
    Int_t outNHitsFit[2];   // raw nHitsFit, as StUPCTrack::getNhitsFit() in the MC
    Int_t outNHitsDEdx[2], outNHitsPoss[2];
    // Scalers of the event
    Int_t outRun, outFill;
    Double_t outZdcRate, outZdcEastRate, outZdcWestRate, outBbcRate; // Hz

    TFile *outFile[2];
    TTree *outTree[2][2];
    for (int sample = 0; sample < 2; sample++)
    {
        outFile[sample] = new TFile(Form("intime_%s.root", sampleName[sample]), "RECREATE");
        for (int sign = 0; sign < 2; sign++)
        {
            TTree *t = new TTree(signName[sign], Form("%s phi candidates, %s pairs, analysis cuts, pileup weight w", sampleName[sample], signName[sign]));
            t->Branch("mass", &outMass);
            t->Branch("pair_pt", &outPairPt);
            t->Branch("pair_y", &outPairY);
            t->Branch("pair_phi", &outPairPhi);
            t->Branch("w", &outW);
            t->Branch("same_half", &outSameHalf);
            t->Branch("vz", &outVz);
            t->Branch("in_window", &outInWindow);
            t->Branch("chi2_kk", &outChi2KK);
            t->Branch("chi2_pipi", &outChi2PiPi);
            t->Branch("pass_track_pt", &outPassTrackPt);
            t->Branch("kaon1_pt", &outPt[0]);
            t->Branch("kaon1_eta", &outEta[0]);
            t->Branch("kaon1_phi", &outPhi[0]);
            t->Branch("kaon1_charge", &outCharge[0]);
            t->Branch("kaon1_nhits", &outNHits[0]);
            t->Branch("kaon1_nhits_fit", &outNHitsFit[0]);
            t->Branch("kaon1_nhits_dedx", &outNHitsDEdx[0]);
            t->Branch("kaon1_nhits_poss", &outNHitsPoss[0]);
            t->Branch("kaon2_pt", &outPt[1]);
            t->Branch("kaon2_eta", &outEta[1]);
            t->Branch("kaon2_phi", &outPhi[1]);
            t->Branch("kaon2_charge", &outCharge[1]);
            t->Branch("kaon2_nhits", &outNHits[1]);
            t->Branch("kaon2_nhits_fit", &outNHitsFit[1]);
            t->Branch("kaon2_nhits_dedx", &outNHitsDEdx[1]);
            t->Branch("kaon2_nhits_poss", &outNHitsPoss[1]);
            t->Branch("run", &outRun);
            t->Branch("fill", &outFill);
            t->Branch("zdc_rate", &outZdcRate);
            t->Branch("zdc_east_rate", &outZdcEastRate);
            t->Branch("zdc_west_rate", &outZdcWestRate);
            t->Branch("bbc_rate", &outBbcRate);
            outTree[sample][sign] = t;
        }
    }

    // Counters for the summary: pairs in the mass window.
    double nWindow[2][2] = {}, sumWWindow[2][2] = {}, nWindowTrackPt[2][2] = {};

    // ---------------------------------------------------------------------------------
    // Loop over the two input trees: unlike-sign (uls_data), like-sign (ls_data)
    // ---------------------------------------------------------------------------------
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign]; // branch prefix: "uls" or "ls"
        TTree *tree = (TTree *)inputFile->Get(p + "_data");

        Double_t mass, pairPt, pairY, pairPhi, chi2PiPi;
        Double_t vx, vy, vz;
        Double_t pt1, pt2, eta1, eta2, phi1, phi2, nSigmaKaon1, nSigmaKaon2;
        Short_t charge1, charge2;
        UShort_t nHits1, nHits2, nHitsFit1, nHitsFit2, nHitsDEdx1, nHitsDEdx2, nHitsPoss1, nHitsPoss2;
        UShort_t bbcEast, bbcWest, nCrossCm, nWestOnly, nEastOnly;
        UInt_t nPrimary;
        Int_t run;
        Double_t zdcRate, zdcEastRate, zdcWestRate, bbcRate;
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_pt", &pairPt);
        tree->SetBranchAddress(p + "_phi_rapidity", &pairY);
        tree->SetBranchAddress(p + "_phi_azimuthal_angle", &pairPhi);
        tree->SetBranchAddress(p + "_phi_x2pipi", &chi2PiPi);
        tree->SetBranchAddress(p + "_pair_event_vx", &vx);
        tree->SetBranchAddress(p + "_pair_event_vy", &vy);
        tree->SetBranchAddress(p + "_pair_event_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_pt", &pt1);
        tree->SetBranchAddress(p + "_kaon2_pt", &pt2);
        tree->SetBranchAddress(p + "_kaon1_eta", &eta1);
        tree->SetBranchAddress(p + "_kaon2_eta", &eta2);
        tree->SetBranchAddress(p + "_kaon1_azimuthal_angle", &phi1);
        tree->SetBranchAddress(p + "_kaon2_azimuthal_angle", &phi2);
        tree->SetBranchAddress(p + "_kaon1_nsigma_kaon", &nSigmaKaon1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_kaon", &nSigmaKaon2);
        tree->SetBranchAddress(p + "_kaon1_charge", &charge1);
        tree->SetBranchAddress(p + "_kaon2_charge", &charge2);
        tree->SetBranchAddress(p + "_kaon1_nhits", &nHits1);
        tree->SetBranchAddress(p + "_kaon2_nhits", &nHits2);
        tree->SetBranchAddress(p + "_kaon1_nhitsfit", &nHitsFit1);
        tree->SetBranchAddress(p + "_kaon2_nhitsfit", &nHitsFit2);
        tree->SetBranchAddress(p + "_kaon1_nhitsDEdx", &nHitsDEdx1);
        tree->SetBranchAddress(p + "_kaon2_nhitsDEdx", &nHitsDEdx2);
        tree->SetBranchAddress(p + "_kaon1_nhitsposs", &nHitsPoss1);
        tree->SetBranchAddress(p + "_kaon2_nhitsposs", &nHitsPoss2);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_vertex_n_cross_cm", &nCrossCm);
        tree->SetBranchAddress(p + "_pair_vertex_n_tpc_west_only", &nWestOnly);
        tree->SetBranchAddress(p + "_pair_vertex_n_tpc_east_only", &nEastOnly);
        tree->SetBranchAddress(p + "_pair_run_number", &run);
        tree->SetBranchAddress(p + "_pair_ZDC_CoincidenceRate", &zdcRate);
        tree->SetBranchAddress(p + "_pair_ZDC_EastRate", &zdcEastRate);
        tree->SetBranchAddress(p + "_pair_ZDC_WestRate", &zdcWestRate);
        tree->SetBranchAddress(p + "_pair_BBC_CoincidenceRate", &bbcRate);

        // -----------------------------------------------------------------------------
        // Loop over the pairs
        // -----------------------------------------------------------------------------
        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);

            // Cuts common to both analyses.
            if (bbcEast != 0 || bbcWest != 0) continue;              // BBC veto
            if (nPrimary != 2) continue;                             // exactly two primary tracks
            if (std::abs(vz - vzCentre) > vzHalfWidth) continue;     // |vz + 5| <= 45 cm
            if (std::hypot(vx, vy) > vrMax) continue;                // vr <= 5 cm
            if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;    // track quality
            if (std::abs(pairY) >= pairYMax) continue;               // pair rapidity
            if (mass <= massLow || mass >= massHigh) continue;       // fit range

            // Kaon PID: chi2 of the two shifted nSigmaKaon values.
            double p1 = pt1 * std::cosh(eta1);
            double p2 = pt2 * std::cosh(eta2);
            if (p1 < shiftPMin) p1 = shiftPMin;
            if (p1 > shiftPMax) p1 = shiftPMax;
            if (p2 < shiftPMin) p2 = shiftPMin;
            if (p2 > shiftPMax) p2 = shiftPMax;
            double corrected1 = nSigmaKaon1 - nSigmaKaonShift->Interpolate(p1);
            double corrected2 = nSigmaKaon2 - nSigmaKaonShift->Interpolate(p2);
            double chi2KK = corrected1 * corrected1 + corrected2 * corrected2;

            // Coherent or incoherent.
            int sample = -1;
            if (pairPt <= cohPairPtMax && chi2KK <= cohChi2KKMax) sample = 0;
            if (pairPt > incPairPtMin && pairPt < incPairPtMax && chi2KK <= incChi2KKMax && chi2PiPi >= incChi2PiPiMin) sample = 1;
            if (sample < 0) continue;

            // Pileup weight.
            bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
            double w = 1;
            if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz - vzCentre)));

            // Fill the output variables.
            outMass = mass;
            outPairPt = pairPt;
            outPairY = pairY;
            outPairPhi = pairPhi;
            outW = w;
            outSameHalf = sameHalf ? 1 : 0;
            outVz = vz;
            outInWindow = (mass > windowLow && mass < windowHigh) ? 1 : 0;
            outChi2KK = chi2KK;
            outChi2PiPi = chi2PiPi;
            outPassTrackPt = (pt1 <= trackPtMax && pt2 <= trackPtMax) ? 1 : 0;
            outPt[0] = pt1;
            outPt[1] = pt2;
            outEta[0] = eta1;
            outEta[1] = eta2;
            outPhi[0] = phi1;
            outPhi[1] = phi2;
            outCharge[0] = charge1;
            outCharge[1] = charge2;
            outNHits[0] = nHits1;
            outNHits[1] = nHits2;
            outNHitsFit[0] = nHitsFit1;
            outNHitsFit[1] = nHitsFit2;
            outNHitsDEdx[0] = nHitsDEdx1;
            outNHitsDEdx[1] = nHitsDEdx2;
            outNHitsPoss[0] = nHitsPoss1;
            outNHitsPoss[1] = nHitsPoss2;
            outRun = run;
            outFill = fillOfRun.count(run) ? fillOfRun[run] : -999;
            outZdcRate = zdcRate;
            outZdcEastRate = zdcEastRate;
            outZdcWestRate = zdcWestRate;
            outBbcRate = bbcRate;
            outTree[sample][sign]->Fill();

            if (outInWindow)
            {
                nWindow[sample][sign]++;
                sumWWindow[sample][sign] += w;
                if (outPassTrackPt) nWindowTrackPt[sample][sign]++;
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Write the trees and a copy of the all-event scaler table
    // ---------------------------------------------------------------------------------
    for (int sample = 0; sample < 2; sample++)
    {
        outFile[sample]->cd();
        outTree[sample][0]->Write();
        outTree[sample][1]->Write();
        TTree *tableCopy = table->CloneTree(-1, "fast");
        tableCopy->Write();
        printf("intime_%s.root: uls %lld pairs, ls %lld pairs in the fit range\n", sampleName[sample], outTree[sample][0]->GetEntries(),
               outTree[sample][1]->GetEntries());
        for (int sign = 0; sign < 2; sign++)
            printf("    %-3s in the mass window: %4.0f pairs (%4.0f with the track-pT flag), sum of w = %.1f\n", signName[sign],
                   nWindow[sample][sign], nWindowTrackPt[sample][sign], sumWWindow[sample][sign]);
        outFile[sample]->Close();
    }
}
