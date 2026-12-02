// Run from mc_analysis/step2_incoherent/folding/:
//     root -l -b -q folding_samples.C
//
// Mirror of step1_coherent/folding/folding_samples.C for incoherent phi -> K+K- (sample == 1).
// Splits MC by source entry parity:
//     even entries (A) -> builds hResponseA and hGenA (nominal slope b = 3.43)
//     odd  entries (B) -> plays independent fake data for both b = 3.43 (nom) and b = 4.23 (alt)
// Writes folding_samples.root beside this macro.
//
// PID: every selected pair, in sample A and in sample B, is weighted with pid_p (probability to
// pass chi2_KK <= 10 and chi2_pipi >= 15, friend tree ../../../data_analysis/PID/incoherent/pid_friend.root),
// as in folding.C and read_minitree.C. The generated histograms do not get it.

#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

void folding_samples()
{
    TFile input("../../efficiencies/minitree/minitree.root", "READ");
    TTree *tree = input.Get<TTree>("mc");
    if (!tree) return;

    tree->AddFriend("pid", "../../../data_analysis/PID/incoherent/pid_friend.root"); // PID pass probability pid_p
    Float_t pidP = 1;

    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"entry", "sample", "w", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim",
                               "n_prim_sum", "n_prim_vertices", "n_stored_vertices",
                               "rc_kp_nhits_fit", "rc_km_nhits_fit", "bbc_east", "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    Long64_t sourceEntry;
    Int_t sample, rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;
    Float_t eventWeight, mcPt, mcY, mcVz, rcPt, rcY, rcMass, vx, vy, vz;

    tree->SetBranchAddress("entry", &sourceEntry);
    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &eventWeight);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &sameVertex);
    tree->SetBranchAddress("rc_kp_vx", &vx);
    tree->SetBranchAddress("rc_kp_vy", &vy);
    tree->SetBranchAddress("rc_kp_vz", &vz);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &vertexTracks);
    tree->SetBranchAddress("n_prim_sum", &primaryTracks);
    tree->SetBranchAddress("n_prim_vertices", &vertices);
    tree->SetBranchAddress("n_stored_vertices", &storedVertices);
    tree->SetBranchAddress("rc_kp_nhits_fit", &hitsPlus);
    tree->SetBranchAddress("rc_km_nhits_fit", &hitsMinus);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchStatus("pid_p", 1);
    tree->SetBranchAddress("pid_p", &pidP);

    // Slopes from b_pt_weight_scan_analysis_bins.root (phi) and b_rho_fit.root (rho).
    const double bNom = 3.4298629752; // nominal phi best-fit slope
    const double bAlt = 4.2621089939; // rho slope for stress test
    const double slopesB[2] = {bNom, bAlt};
    const char *tagsB[2]    = {"phi_best", "rho_best"};

    const double ptTruthEdges[] = {0.200, 0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900, 1.000};
    const double ptRecoEdges[]  = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
    const double yTruthEdges[]  = {-0.55, -0.50, -0.30, -0.10, 0.10, 0.30, 0.50, 0.55};
    const double yRecoEdges[]   = {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50};

    TFile output("folding_samples.root", "RECREATE");
    if (output.IsZombie()) return;

    TDirectory *dirs[2] = {&output, output.mkdir("rapidity")};
    TH1D *genA[2], *genB[2][2], *recB[2][2];
    TH2D *countsA[2];

    for (int proj = 0; proj < 2; ++proj) {
        const bool rapidity = (proj == 1);
        const int nTruth = rapidity ? 7 : 9;
        const int nReco  = rapidity ? 5 : 7;
        const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
        const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
        const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
        const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";

        dirs[proj]->cd();
        TParameter<double>("slopeA", bNom).Write();
        genA[proj]    = new TH1D("hGenA", "Generated A", nTruth, truthEdges);
        countsA[proj] = new TH2D("hCountsA", "Selected A;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
        genA[proj]->Sumw2();
        countsA[proj]->Sumw2();

        for (int c = 0; c < 2; ++c) {
            TParameter<double>(Form("slopeB_%s", tagsB[c]), slopesB[c]).Write();
            genB[proj][c] = new TH1D(Form("hGenB_%s", tagsB[c]), "Generated B", nTruth, truthEdges);
            recB[proj][c] = new TH1D(Form("hRecB_%s", tagsB[c]), "Direct B;" + recoAxis + ";Weighted MC yield", nReco, recoEdges);
            genB[proj][c]->Sumw2();
            recB[proj][c]->Sumw2();
        }
    }

    // Single pass over minitree
    const Long64_t nEntries = tree->GetEntries();
    for (Long64_t entry = 0; entry < nEntries; ++entry) {
        tree->GetEntry(entry);
        if (sample != 1 || std::abs(mcVz + 5) > 45) continue;

        double pt = mcPt;
        bool selected = rcBoth && sameVertex && vertexTracks == 2 && primaryTracks == 2 &&
                        vertices == storedVertices && !bbcEast && !bbcWest &&
                        std::abs(vz + 5) <= 45 && std::hypot(vx, vy) <= 5 &&
                        hitsPlus >= 21 && hitsMinus >= 21 && std::abs(rcY) < 0.5 &&
                        rcPt > 0.3 && rcPt < 0.9 && rcMass > 1.00 && rcMass < 1.04;

        bool inTruthPt = std::abs(mcY) < 0.5 && mcPt >= 0.200 && mcPt <= 1.000;
        bool inTruthY  = mcPt > 0.300 && mcPt < 0.900;
        double truthPt = (mcPt >= 1.0f) ? std::nextafter(1.0, 0.) : double(mcPt);
        double truthY  = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[7], 0.));

        if (sourceEntry % 2 == 0) {
            double wA = eventWeight * pt * std::exp(-bNom * pt * pt);
            if (inTruthPt) {
                genA[0]->Fill(truthPt, wA);
                if (selected) countsA[0]->Fill(rcPt, truthPt, wA * pidP);
            }
            if (inTruthY) {
                genA[1]->Fill(truthY, wA);
                if (selected) countsA[1]->Fill(rcY, truthY, wA * pidP);
            }
        } else {
            for (int c = 0; c < 2; ++c) {
                double wB = eventWeight * pt * std::exp(-slopesB[c] * pt * pt);
                if (inTruthPt) {
                    genB[0][c]->Fill(truthPt, wB);
                    if (selected) recB[0][c]->Fill(rcPt, wB * pidP);
                }
                if (inTruthY) {
                    genB[1][c]->Fill(truthY, wB);
                    if (selected) recB[1][c]->Fill(rcY, wB * pidP);
                }
            }
        }
    }

    // Build normalized hResponseA and write everything
    for (int proj = 0; proj < 2; ++proj) {
        const bool rapidity = (proj == 1);
        const int nTruth = rapidity ? 7 : 9;
        const int nReco  = rapidity ? 5 : 7;

        dirs[proj]->cd();
        TH2D *hRespA = (TH2D *)countsA[proj]->Clone("hResponseA");
        hRespA->SetTitle("Response A");
        hRespA->Reset();

        for (int j = 1; j <= nTruth; ++j) {
            double generated = genA[proj]->GetBinContent(j);
            if (generated <= 0) continue;
            for (int i = 1; i <= nReco; ++i) {
                double p = countsA[proj]->GetBinContent(i, j) / generated;
                double selVar = std::pow(countsA[proj]->GetBinError(i, j), 2);
                double remVar = std::pow(genA[proj]->GetBinError(j), 2) - selVar;
                double var = (1 - p) * (1 - p) * selVar + p * p * remVar;
                hRespA->SetBinContent(i, j, p);
                hRespA->SetBinError(i, j, std::sqrt(std::max(0., var)) / generated);
            }
        }

        genA[proj]->Write();
        countsA[proj]->Write();
        hRespA->Write();
        for (int c = 0; c < 2; ++c) {
            genB[proj][c]->Write();
            recB[proj][c]->Write();
        }
    }

    output.Close();
    std::printf("Wrote folding_samples.root (A: b=%.2f, B: nom=%.2f, alt=%.2f)\n", bNom, bNom, bAlt);
}
