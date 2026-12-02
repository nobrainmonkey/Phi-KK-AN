// Run from mc_analysis/step2_incoherent/folding/:
//     root -l -b -q folding.C
//
// Mirror of step1_coherent/folding/folding.C for incoherent phi -> K+K- (sample == 1).
// Writes raw histograms, normalized responses (hResponseNorm, hMigration), and MC covariances
// to folding.root beside this macro, with matching PDF and PNG files.
//   Root directory : nominal slope b = 3.43 (GeV/c)^-2 (fitted to incoherent phi data)
//   alt_response/  : alternative slope b = 4.23 (GeV/c)^-2 (+2 sigma, for prior cross-check)
//
// PID: a selected pair passes the PID cuts (chi2_KK <= 10, chi2_pipi >= 15) with probability
// pid_p, from the friend tree ../../../data_analysis/PID/incoherent/pid_friend.root (as read_minitree.C).
// Selected fills (hRec, hResponse, hRecoAll, hFeedIn) get weight * pid_p; the part that fails
// the PID, weight * (1 - pid_p), goes to hMiss, so hGen = selected + hMiss still holds.

#include "TFile.h"
#include "TDirectory.h"
#include "TParameter.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TString.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

void folding()
{
    TFile input("../../efficiencies/minitree/minitree.root", "READ");
    TTree *tree = input.Get<TTree>("mc");
    if (!tree) {
        std::printf("Could not open tree mc in %s\n", input.GetName());
        return;
    }

    TFile data("../../../data_analysis/mass_fit_yield/output_2d/incoherent/yield_2d_incoherent.root", "READ");
    TH1D *signalPt = data.Get<TH1D>("proj_pt_sub");
    TH1D *signalY  = data.Get<TH1D>("proj_y_sub");
    if (!signalPt || !signalY) {
        std::printf("Missing the incoherent measured signal spectra\n");
        return;
    }

    const TString outName = "folding";
    TFile output(outName + ".root", "RECREATE");
    if (output.IsZombie()) return;
    output.cd();
    signalPt->Write("hDataPt");
    signalY->Write("hDataY");

    tree->AddFriend("pid", "../../../data_analysis/PID/incoherent/pid_friend.root"); // PID pass probability pid_p
    Float_t pidP = 1;

    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"sample", "w", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum",
                               "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit",
                               "bbc_east", "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    Int_t sample;
    Float_t eventWeight, mcPt, mcY, mcVz;
    Float_t rcPt, rcY, rcMass, vx, vy, vz;
    Int_t rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;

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

    // Incoherent bin edges (9 pT truth bins: 1 lower outer + 7 fiducial + 1 upper outer; 7 y truth bins)
    const double ptTruthEdges[] = {0.200, 0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900, 1.000};
    const double ptRecoEdges[]  = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
    const double yTruthEdges[]  = {-0.55, -0.50, -0.30, -0.10, 0.10, 0.30, 0.50, 0.55};
    const double yRecoEdges[]   = {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50};

    // Build both nominal phi (b = 3.4299, from b_pt_weight_scan_analysis_bins.root)
    // and cross-check rho (b = 4.2621, from b_rho_fit.root) responses in ONE pass over the tree.
    const double slopes[2] = {3.4298629752, 4.2621089939};
    const char *labels[2]  = {"phi", "rho"};
    double meanShape[2] = {0, 0};
    for (int m = 0; m < 2; ++m) {
        for (int k = 0; k < 2000; ++k) {
            double pt = 1.0 * (k + 0.5) / 2000;
            meanShape[m] += pt * std::exp(-slopes[m] * pt * pt) / 2000;
        }
    }

    TDirectory *dirs[2][2];
    TH1D *hGen[2][2], *hRec[2][2], *hMiss[2][2], *hFeedIn[2][2], *hRecoAll[2][2];
    TH2D *hResponse[2][2];

    for (int m = 0; m < 2; ++m) {
        TDirectory *group = (m == 1) ? output.mkdir("rho_response") : &output;
        for (int proj = 0; proj < 2; ++proj) {
            const bool rapidity = (proj == 1);
            const int nTruth = rapidity ? 7 : 9;
            const int nReco  = rapidity ? 5 : 7;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
            const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";

            dirs[m][proj] = rapidity ? group->mkdir("rapidity") : group;
            dirs[m][proj]->cd();
            TParameter<double>("slopeB", slopes[m]).Write();

            hGen[m][proj]      = new TH1D(rapidity ? "hYGen" : "hPtGen", "Generated;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            hRec[m][proj]      = new TH1D(rapidity ? "hYRec" : "hPtRec", "Reconstructed;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hResponse[m][proj] = new TH2D("hResponse", "Response;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
            hMiss[m][proj]     = new TH1D("hMiss", "Generated in acceptance, missed;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            hFeedIn[m][proj]   = new TH1D("hFeedIn", "Selected from outside truth acceptance;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hRecoAll[m][proj]  = new TH1D("hRecoAll", "All selected pairs;" + recoAxis + ";Weighted pairs", nReco, recoEdges);

            hGen[m][proj]->Sumw2();
            hRec[m][proj]->Sumw2();
            hResponse[m][proj]->Sumw2();
            hMiss[m][proj]->Sumw2();
            hFeedIn[m][proj]->Sumw2();
            hRecoAll[m][proj]->Sumw2();
        }
    }

    // Single pass over minitree for all 4 (model x projection) combinations
    const Long64_t entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        tree->GetEntry(entry);
        if (sample != 1) continue; // incoherent sample only

        double pt = mcPt;
        double wModel[2];
        for (int m = 0; m < 2; ++m) {
            wModel[m] = eventWeight * pt * std::exp(-slopes[m] * pt * pt) / meanShape[m];
        }

        bool goodVertex = rcBoth && sameVertex && vertexTracks == 2 &&
                          primaryTracks == 2 && vertices == storedVertices &&
                          std::abs(vz + 5) <= 45 && std::hypot(vx, vy) <= 5;
        bool selected = goodVertex && !bbcEast && !bbcWest && hitsPlus >= 21 && hitsMinus >= 21 &&
                        std::abs(rcY) < 0.5 && rcPt > 0.3 && rcPt < 0.9 && rcMass > 1.00 && rcMass < 1.04;

        bool inVz = std::abs(mcVz + 5) <= 45;
        bool inTruthPt = inVz && std::abs(mcY) < 0.5 && mcPt >= 0.200 && mcPt <= 1.000;
        bool inTruthY  = inVz && mcPt > 0.300 && mcPt < 0.900;

        double truthPt = (mcPt >= 1.0f) ? std::nextafter(1.0, 0.) : double(mcPt);
        double truthY  = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[7], 0.));

        for (int m = 0; m < 2; ++m) {
            double wt = wModel[m];          // generated weight
            double wtPass = wt * pidP;       // selected pair that passes the PID
            double wtFail = wt * (1 - pidP); // selected pair that fails the PID: counted as missed

            // pT projection (proj = 0)
            if (selected) hRecoAll[m][0]->Fill(rcPt, wtPass);
            if (!inTruthPt) {
                if (selected) hFeedIn[m][0]->Fill(rcPt, wtPass);
            } else {
                hGen[m][0]->Fill(truthPt, wt);
                if (!selected) {
                    hMiss[m][0]->Fill(truthPt, wt);
                } else {
                    hRec[m][0]->Fill(rcPt, wtPass);
                    hResponse[m][0]->Fill(rcPt, truthPt, wtPass);
                    hMiss[m][0]->Fill(truthPt, wtFail);
                }
            }

            // rapidity projection (proj = 1)
            if (selected) hRecoAll[m][1]->Fill(rcY, wtPass);
            if (!inTruthY) {
                if (selected) hFeedIn[m][1]->Fill(rcY, wtPass);
            } else {
                hGen[m][1]->Fill(truthY, wt);
                if (!selected) {
                    hMiss[m][1]->Fill(truthY, wt);
                } else {
                    hRec[m][1]->Fill(rcY, wtPass);
                    hResponse[m][1]->Fill(rcY, truthY, wtPass);
                    hMiss[m][1]->Fill(truthY, wtFail);
                }
            }
        }
    }

    // Normalize responses, compute MC covariances, verify closure, plot and save
    gStyle->SetOptStat(0);
    for (int m = 0; m < 2; ++m) {
        for (int proj = 0; proj < 2; ++proj) {
            const bool rapidity = (proj == 1);
            const int nTruth = rapidity ? 7 : 9;
            const int nReco  = rapidity ? 5 : 7;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
            const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";
            const TString observable = rapidity ? "pair rapidity" : "pair p_{T}";
            const TString plotName = outName + (m == 1 ? "_rho" : "") + (rapidity ? "_y" : "");

            dirs[m][proj]->cd();
            TH2D *hRespNorm = (TH2D *)hResponse[m][proj]->Clone("hResponseNorm");
            TH2D *hMig      = (TH2D *)hResponse[m][proj]->Clone("hMigration");
            hRespNorm->SetTitle(Form("Response including efficiency (%s b=%.2f)", labels[m], slopes[m]));
            hMig->SetTitle(Form("Migration among selected pairs (%s b=%.2f)", labels[m], slopes[m]));
            hRespNorm->Reset();
            hMig->Reset();

            TH1D *hSelectedTruth = hResponse[m][proj]->ProjectionY("hSelectedTruth", 1, nReco, "e");
            TH1D *hEfficiency = (TH1D *)hGen[m][proj]->Clone("hEfficiency");
            hEfficiency->SetTitle("Selection efficiency;" + truthAxis + ";Efficiency");
            hEfficiency->Divide(hSelectedTruth, hGen[m][proj], 1, 1, "B");

            TString covTitle = "MC statistical covariance;" + recoAxis + " i;" + recoAxis + " k;" + truthAxis;
            TH3D fullCov("hResponseNormCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
            TH3D migrationCov("hMigrationCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);

            for (int j = 1; j <= nTruth; ++j) {
                double generated = hGen[m][proj]->GetBinContent(j);
                double selected  = hSelectedTruth->GetBinContent(j);
                double genVar = std::pow(hGen[m][proj]->GetBinError(j), 2);
                double selVar = std::pow(hSelectedTruth->GetBinError(j), 2);
                if (generated <= 0) continue;

                for (int i = 1; i <= nReco; ++i) {
                    double cell = hResponse[m][proj]->GetBinContent(i, j);
                    hRespNorm->SetBinContent(i, j, cell / generated);
                    if (selected > 0) hMig->SetBinContent(i, j, cell / selected);
                }

                for (int i = 1; i <= nReco; ++i) {
                    double vi = std::pow(hResponse[m][proj]->GetBinError(i, j), 2);
                    double ri = hRespNorm->GetBinContent(i, j);
                    double mi = hMig->GetBinContent(i, j);
                    for (int k = 1; k <= nReco; ++k) {
                        double vk = std::pow(hResponse[m][proj]->GetBinError(k, j), 2);
                        double diag = (i == k) ? vi : 0.;
                        double rk = hRespNorm->GetBinContent(k, j);
                        double covR = (diag - rk * vi - ri * vk + ri * rk * genVar) / (generated * generated);
                        fullCov.SetBinContent(i, k, j, covR);
                        if (selected > 0) {
                            double mk = hMig->GetBinContent(k, j);
                            double covM = (diag - mk * vi - mi * vk + mi * mk * selVar) / (selected * selected);
                            migrationCov.SetBinContent(i, k, j, covM);
                        }
                    }
                    hRespNorm->SetBinError(i, j, std::sqrt(std::max(0., fullCov.GetBinContent(i, i, j))));
                    hMig->SetBinError(i, j, std::sqrt(std::max(0., migrationCov.GetBinContent(i, i, j))));
                }
            }

            // Folding self-check
            TH1D *hFolded = (TH1D *)hRec[m][proj]->Clone("hFolded");
            hFolded->Reset("ICESM");
            for (int i = 1; i <= nReco; ++i) {
                double val = 0;
                for (int j = 1; j <= nTruth; ++j)
                    val += hRespNorm->GetBinContent(i, j) * hGen[m][proj]->GetBinContent(j);
                hFolded->SetBinContent(i, val);
                hFolded->SetBinError(i, hRec[m][proj]->GetBinError(i));
            }

            TH1D *hPctDiff = (TH1D *)hRec[m][proj]->Clone("hPctDiff");
            hPctDiff->Reset("ICESM");
            for (int i = 1; i <= nReco; ++i) {
                double rec = hRec[m][proj]->GetBinContent(i);
                double pct = (rec != 0) ? 100.0 * (hFolded->GetBinContent(i) - rec) / rec : 0.0;
                hPctDiff->SetBinContent(i, pct);
                hPctDiff->SetBinError(i, 0.0);
            }

            dirs[m][proj]->cd();
            hFolded->Write();
            hPctDiff->Write();
            hGen[m][proj]->Write();
            hRec[m][proj]->Write();
            hResponse[m][proj]->Write();
            hRespNorm->Write();
            hMig->Write();
            hSelectedTruth->Write();
            hEfficiency->Write();
            hMiss[m][proj]->Write();
            hFeedIn[m][proj]->Write();
            hRecoAll[m][proj]->Write();
            fullCov.Write();
            migrationCov.Write();

            // Plot response & migration matrices
            TCanvas canvas(Form("cMat_%d_%d", m, proj), "Incoherent " + observable, 1280, 560);
            canvas.Divide(2, 1);
            gStyle->SetPaintTextFormat(".3f");
            canvas.cd(1)->SetRightMargin(0.16);
            hRespNorm->SetMarkerSize(1.2);
            hRespNorm->Draw("COLZ TEXT");
            canvas.cd(2)->SetRightMargin(0.16);
            hMig->SetMarkerSize(1.2);
            hMig->Draw("COLZ TEXT");
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");

            std::printf("Incoherent %s (%s b=%.2f): diagonal migration =", observable.Data(), labels[m], slopes[m]);
            for (int b = 1; b <= nReco; ++b) std::printf(" %.3f", hMig->GetBinContent(b, b + 1));
            std::printf("\n");
        }
    }
    output.Close();
}
