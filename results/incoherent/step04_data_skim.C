// Run from results/incoherent/:   root -l -b -q 'step04_data_skim.C("nominal")'
//
// STEP 4. Data skim: the incoherent phi -> K+ K- candidates that pass the analysis cuts of cuts.h,
// each with its pileup (in-time) weight.
//
// Reads
//   inputPhiData                                              pair tuple: trees uls_data, ls_data; zdc_rate_table
//   output/<variation>/nsigma_kaon_shift/nsigma_kaon_shift.root   hMeanNSigmaKaon       (step 2)
//   output/<variation>/pileup_weight/pileup_weight.root           w_same_half           (step 3)
// Writes
//   output/<variation>/data_skim/skim.root
//       tree "uls"             unlike-sign pairs
//       tree "ls"              like-sign pairs (same cuts, same weight formula)
//       tree "zdc_rate_table"  copy of the all-event scaler table (run, fill, ZDC rates, n_events):
//                              the target of the MC event weight (step 11)
//   output/<variation>/data_skim/skim.txt   the cuts and the number of pairs
//
// Cuts, applied to both signs:
//     BBC veto (cutBbcVeto: none, either side or both sides); exactly 2 primary tracks in the event (if cutRequireNPrim2);
//     |vz - cutVzCentre| <= cutVzHalfWidth; vr <= cutVrMax; nhits >= cutNHitsMin on both tracks;
//     |pair y| < cutPairYMax; fitMassMin < M_KK < fitMassMax (the range of the mass fit);
//     cutPairPtMin < pair pT < cutPairPtMax; chi2_KK <= cutChi2KKMax; chi2_pipi >= cutChi2PiPiMin
//   chi2_KK   = sum over the two tracks of (nSigmaKaon - shift(p))^2
//   chi2_pipi = sum over the two tracks of nSigmaPion^2 (from the tuple): the pion rejection
//   The flag pass_track_pt (both tracks pT <= 0.2 GeV/c) is only stored, not used.
//
// Pileup weight of a pair: the probability that it is in time.
//     same_half = !(n_cross_cm > 0 || (n_tpc_west_only > 0 && n_tpc_east_only > 0))
//     w = same_half ? w_same_half(|vz - pileupVzCentre|) : 1
// Out-of-time pairs can only keep a common vertex if both tracks are in the same TPC half.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>
#include "cuts.h"
#include "inputs.h"

void step04_data_skim(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "data_skim");

    const double trackPtMax = 0.2;          // GeV/c, only stored as a flag
    const char *signName[2] = {"uls", "ls"}; // sign 0, 1

    // ---------------------------------------------------------------------------------
    // Inputs: data file, pileup weight, kaon PID shift, run -> fill
    // ---------------------------------------------------------------------------------
    TFile *inputFile = TFile::Open(inputPhiData, "READ");

    TFile *weightFile = TFile::Open("output/" + variation + "/pileup_weight/pileup_weight.root");
    TH1D *wSameHalf = (TH1D *)weightFile->Get("w_same_half");

    TFile *calibrationFile = TFile::Open("output/" + variation + "/nsigma_kaon_shift/nsigma_kaon_shift.root");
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
    // Output: one tree per sign, the same branches in both
    // ---------------------------------------------------------------------------------
    // Pair
    Double_t outMass, outPairPt, outPairY, outPairPhi;
    Double_t outW;          // pileup weight
    Int_t outSameHalf;      // 1: both tracks in one TPC half
    Double_t outVz;         // cm
    Int_t outInWindow;      // 1: inside the phi mass window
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

    TFile *outFile = new TFile(outDir + "skim.root", "RECREATE");
    TTree *outTree[2];
    for (int sign = 0; sign < 2; sign++)
    {
        TTree *t = new TTree(signName[sign], Form("%s phi candidates, %s pairs, analysis cuts, pileup weight w", sampleName, signName[sign]));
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
        outTree[sign] = t;
    }

    // Counters for the summary: pairs in the mass window.
    double nWindow[2] = {}, sumWWindow[2] = {}, nWindowTrackPt[2] = {};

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

            // Event and track cuts.
            if (!passBbcVeto(bbcEast != 0, bbcWest != 0)) continue;            // BBC veto (cutBbcVeto in cuts.h)
            if (cutRequireNPrim2 && nPrimary != 2) continue;              // exactly two primary tracks in the event
            if (std::abs(vz - cutVzCentre) > cutVzHalfWidth) continue;    // vertex z
            if (std::hypot(vx, vy) > cutVrMax) continue;                  // vertex r
            if (nHits1 < cutNHitsMin || nHits2 < cutNHitsMin) continue;   // track quality
            if (std::abs(pairY) >= cutPairYMax) continue;                 // pair rapidity
            if (mass <= fitMassMin || mass >= fitMassMax) continue;       // range of the mass fit
            if (pairPt <= cutPairPtMin || pairPt >= cutPairPtMax) continue; // incoherent pair pT
            if (chi2PiPi < cutChi2PiPiMin) continue;                      // pion rejection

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
            if (chi2KK > cutChi2KKMax) continue;

            // Pileup weight.
            bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
            double w = 1;
            if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz - pileupVzCentre)));

            // Fill the output variables.
            outMass = mass;
            outPairPt = pairPt;
            outPairY = pairY;
            outPairPhi = pairPhi;
            outW = w;
            outSameHalf = sameHalf ? 1 : 0;
            outVz = vz;
            outInWindow = (mass > cutMassWindowLow && mass < cutMassWindowHigh) ? 1 : 0;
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
            outTree[sign]->Fill();

            if (outInWindow)
            {
                nWindow[sign]++;
                sumWWindow[sign] += w;
                if (outPassTrackPt) nWindowTrackPt[sign]++;
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Write the trees, a copy of the all-event scaler table, and the summary
    // ---------------------------------------------------------------------------------
    outFile->cd();
    outTree[0]->Write();
    outTree[1]->Write();
    TTree *tableCopy = table->CloneTree(-1, "fast");
    tableCopy->Write();

    FILE *summary = fopen(outDir + "skim.txt", "w");
    fprintf(summary, "# %s data skim, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "# |vz - (%g)| <= %g cm, vr <= %g cm, nhits >= %d, |y| < %g, %g < pT < %g GeV/c, chi2_KK <= %g, chi2_pipi >= %g\n", cutVzCentre,
            cutVzHalfWidth, cutVrMax, cutNHitsMin, cutPairYMax, cutPairPtMin, cutPairPtMax, cutChi2KKMax, cutChi2PiPiMin);
    fprintf(summary, "# fit range %.6f - %g GeV/c^2, mass window %g - %g GeV/c^2\n", fitMassMin, fitMassMax, cutMassWindowLow, cutMassWindowHigh);
    for (int sign = 0; sign < 2; sign++)
    {
        fprintf(summary, "%-3s pairs in the fit range: %lld; in the mass window: %.0f (%.0f with the track-pT flag), sum of w = %.2f\n",
                signName[sign], outTree[sign]->GetEntries(), nWindow[sign], nWindowTrackPt[sign], sumWWindow[sign]);
        printf("%-3s pairs in the fit range: %lld; in the mass window: %.0f (%.0f with the track-pT flag), sum of w = %.2f\n",
               signName[sign], outTree[sign]->GetEntries(), nWindow[sign], nWindowTrackPt[sign], sumWWindow[sign]);
    }
    fclose(summary);
    outFile->Close();
}
