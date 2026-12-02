// Run from mc_analysis/step1_coherent/folding/ with root -l -b -q folding.C
// Writes the raw histograms, two normalized responses, and their MC covariances
// to folding.root beside this macro, with matching PDF and PNG files.
#include "TFile.h"
#include "TDirectory.h"
#include "TParameter.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"

void folding()
{
    // Open the minitree for reading.
    TFile input("../../efficiencies/minitree/minitree.root", "READ");
    TTree *tree = input.Get<TTree>("mc");

    if (!tree)
    {
        std::printf("Could not open tree mc in %s\n", input.GetName());
        return;
    }

    // Read the measured coherent signal yields before applying any efficiency correction.
    TFile data("../../../data_analysis/mass_fit_yield/output_2d/coherent/yield_2d_coherent.root", "READ");
    TH1D *signalPt = data.Get<TH1D>("proj_pt_sub");
    TH1D *signalY = data.Get<TH1D>("proj_y_sub");
    if (!signalPt || !signalY) {
        std::printf("Missing the coherent measured signal spectra\n");
        return;
    }

    // Replace the previous outputs for this macro on each run.
    const TString outName = "folding";
    TFile output(outName + ".root", "RECREATE");
    if (output.IsZombie()) return;
    output.cd();
    signalPt->Write("hDataPt");
    signalY->Write("hDataY");

    // Read only the minitree branches used by these two projections.
    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"sample", "w", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum",
                               "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit", "bbc_east",
                               "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    // Generated pair and event weight from the friend tree.
    Int_t sample;
    Float_t eventWeight, mcPt, mcY, mcVz;
    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &eventWeight);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_vz", &mcVz);

    // Reconstructed pair, vertex, track quality and BBC bits.
    Float_t rcPt, rcY, rcMass, vx, vy, vz;
    Int_t rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;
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

    // Both projections use the same selections, event weights and folding calculation.
    const double ptTruthEdges[] = {0, 0.030, 0.050, 0.065, 0.100, 0.150};
    const double ptRecoEdges[] = {0, 0.030, 0.050, 0.065, 0.100};
    const double yTruthEdges[] = {-0.55, -0.50, -0.25, 0.25, 0.50, 0.55};
    const double yRecoEdges[] = {-0.50, -0.25, 0.25, 0.50};
    // Build each response with its fitted pT slope. Keep the original rho keys at the file root.
    for (int model = 0; model < 2; ++model) {
        const bool phiResponse = model == 1;
        const double slopeA = phiResponse ? 357.0502597385 : 410.6249149276;
        const char *responseLabel = phiResponse ? "phi" : "rho";
        TDirectory *group = phiResponse ? output.mkdir("phi_response") : &output;
        // Normalize the chosen generated pT shape over the flat generated range, as in read_minitree.C.
        const double c = 0.914, s = 0.02053;
        double meanShape = 0;
        for (int k = 0; k < 1500; ++k)
        {
            double pt = 0.15 * (k + 0.5) / 1500;
            meanShape += pt * std::exp(-slopeA * pt * pt) * (1 - c * std::exp(-pt * pt / (2 * s * s))) / 1500;
        }

        for (int projection = 0; projection < 2; ++projection) {
            const bool rapidity = projection == 1;
            const int nTruth = 5, nReco = rapidity ? 3 : 4;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges = rapidity ? yRecoEdges : ptRecoEdges;
            const TString recoAxis = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";
            const TString observable = rapidity ? "pair rapidity" : "pair p_{T}";
            TDirectory *dir = rapidity ? group->mkdir("rapidity") : group;
            dir->cd();
            TParameter<double>("slopeA",slopeA).Write();
            const TString plotName = outName + (phiResponse ? "_phi" : "") + (rapidity ? "_y" : "");
            std::printf("\nCoherent %s, %s response\n", observable.Data(), responseLabel);

            // Keep the sum of squared event weights in each bin before any fills.
            TH1D *hGen = new TH1D(rapidity ? "hYGen" : "hPtGen", "Generated;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            TH1D *hRec = new TH1D(rapidity ? "hYRec" : "hPtRec", "Reconstructed;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            TH2D *hResponse = new TH2D("hResponse", "Response;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
            // Missed pairs are counted in truth bins. Feed-in is counted in reconstructed bins.
            TH1D hMiss("hMiss", "Generated in acceptance, missed;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            TH1D hFeedIn("hFeedIn", "Selected from outside truth acceptance;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            TH1D hRecoAll("hRecoAll", "All selected pairs;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hMiss.Sumw2();
            hFeedIn.Sumw2();
            hRecoAll.Sumw2();
            hGen->Sumw2();
            hRec->Sumw2();
            hResponse->Sumw2();

            // Loop over the coherent sample. Both fill points use the same weight.
            const Long64_t entries = tree->GetEntries();
            for (Long64_t entry = 0; entry < entries; ++entry)
            {
                tree->GetEntry(entry);
                if (sample != 0)
                    continue;
                double pt = mcPt;
                double shape = pt * std::exp(-slopeA * pt * pt) * (1 - c * std::exp(-pt * pt / (2 * s * s)));
                double weight = eventWeight * shape / meanShape;

                // Define the truth acceptance separately for each measured spectrum.
                bool insideTruth = std::abs(mcVz + 5) <= 45;
                double truthValue = mcPt;
                double recoValue = rcPt;
                if (rapidity) {
                    insideTruth = insideTruth && mcPt <= 0.1;
                    truthValue = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[nTruth], 0.));
                    recoValue = rcY;
                } else {
                    insideTruth = insideTruth && std::abs(mcY) < 0.5;
                    if (mcPt == 0.15f) truthValue = std::nextafter(ptTruthEdges[nTruth], 0.);
                }

                // Apply the nominal coherent cuts to the reconstructed pair.
                bool goodVertex = rcBoth && sameVertex && vertexTracks == 2 &&
                                  primaryTracks == 2 && vertices == storedVertices &&
                                  std::abs(vz + 5) <= 45 && std::hypot(vx, vy) <= 5;
                bool selected = goodVertex && !bbcEast && !bbcWest && hitsPlus >= 21 && hitsMinus >= 21 &&
                                std::abs(rcY) < 0.5 && rcPt <= 0.1 && rcMass > 1.00 && rcMass < 1.04;

                // Keep selected feed-in separate from the response for in-acceptance truth.
                if (selected) hRecoAll.Fill(recoValue, weight);
                if (!insideTruth) {
                    if (selected) hFeedIn.Fill(recoValue, weight);
                    continue;
                }

                // Every truth pair is either missed or contributes to one response cell.
                hGen->Fill(truthValue, weight);
                if (!selected) {
                    hMiss.Fill(truthValue, weight);
                    continue;
                }
                hRec->Fill(recoValue, weight);
                hResponse->Fill(recoValue, truthValue, weight);
            }

            // Full response divides by all generated pairs. Migration divides by selected pairs
            // reconstructed inside the measured range. Each denominator is for one truth bin j.
            TH2D *hResponseNorm = (TH2D *)hResponse->Clone("hResponseNorm");
            TH2D *hMigration = (TH2D *)hResponse->Clone("hMigration");
            hResponseNorm->SetTitle(Form("Response including efficiency (%s slope)", responseLabel));
            hMigration->SetTitle(Form("Migration among selected pairs (%s slope)", responseLabel));
            hResponseNorm->Reset();
            hMigration->Reset();
            TH1D *hSelectedTruth = hResponse->ProjectionY("hSelectedTruth", 1, nReco, "e");
            TH1D *hEfficiency = (TH1D *)hGen->Clone("hEfficiency");
            hEfficiency->SetTitle("Selection efficiency;" + truthAxis + ";Efficiency");
            hEfficiency->Divide(hSelectedTruth, hGen, 1, 1, "B");

            // Axes i and k are reconstructed bins. Axis j is the common generated bin.
            TString covTitle = "MC statistical covariance;" + recoAxis + " i;" + recoAxis + " k;" + truthAxis;
            TH3D fullCov("hResponseNormCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
            TH3D migrationCov("hMigrationCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
            for (int j = 1; j <= nTruth; ++j) {
                double generated = hGen->GetBinContent(j);
                double selected = hSelectedTruth->GetBinContent(j);
                double genVar = std::pow(hGen->GetBinError(j), 2);
                double selVar = std::pow(hSelectedTruth->GetBinError(j), 2);
                if (generated <= 0 || selected <= 0) {
                    std::printf("Empty generated or selected truth bin %d in %s\n", j, dir->GetPath());
                    if (generated <= 0) continue;
                }

                // Divide the same raw cell by all generated pairs or by selected pairs.
                for (int i = 1; i <= nReco; ++i) {
                    double cell = hResponse->GetBinContent(i,j);
                    hResponseNorm->SetBinContent(i,j,cell/generated);
                    if (selected > 0) hMigration->SetBinContent(i,j,cell/selected);
                }

                // Both denominators contain the cell. Propagate their shared counting errors.
                for (int i = 1; i <= nReco; ++i) {
                    double vi = std::pow(hResponse->GetBinError(i,j), 2);
                    double ri = hResponseNorm->GetBinContent(i,j);
                    double mi = hMigration->GetBinContent(i,j);
                    for (int k = 1; k <= nReco; ++k) {
                        double vk = std::pow(hResponse->GetBinError(k,j), 2);
                        double diagonal = (i == k) ? vi : 0.;
                        double rk = hResponseNorm->GetBinContent(k,j);
                        double covR = (diagonal - rk*vi - ri*vk + ri*rk*genVar)/(generated*generated);
                        fullCov.SetBinContent(i,k,j,covR);
                        if (selected > 0) {
                            double mk = hMigration->GetBinContent(k,j);
                            double covM = (diagonal - mk*vi - mi*vk + mi*mk*selVar)/(selected*selected);
                            migrationCov.SetBinContent(i,k,j,covM);
                        }
                    }
                    hResponseNorm->SetBinError(i,j,std::sqrt(std::max(0.,fullCov.GetBinContent(i,i,j))));
                    hMigration->SetBinError(i,j,std::sqrt(std::max(0.,migrationCov.GetBinContent(i,i,j))));
                }
            }
            // Verify folding: hResponseNorm * hGen should reproduce hRec bin contents.
            TH1D *hFolded = (TH1D *)hRec->Clone("hFolded");
            hFolded->Reset("ICESM");
            for (int i = 1; i <= nReco; ++i)
            {
                double val = 0.0;
                for (int j = 1; j <= nTruth; ++j)
                {
                    double P_ij = hResponseNorm->GetBinContent(i, j);
                    double G_j = hGen->GetBinContent(j);
                    val += P_ij * G_j;
                }
                hFolded->SetBinContent(i, val);
                // Folding the same events recovers their direct weighted count and its error.
                hFolded->SetBinError(i, hRec->GetBinError(i));
            }
            // Build percent difference histogram: 100 * (Folded - hRec) / hRec.
            TH1D *hPctDiff = (TH1D *)hRec->Clone("hPctDiff");
            hPctDiff->Reset("ICESM");
            double maxAbsPct = 0.0;
            for (int i = 1; i <= nReco; ++i)
            {
                double rec  = hRec->GetBinContent(i);
                double fold = hFolded->GetBinContent(i);
                double pct  = (rec != 0.0) ? 100.0 * (fold - rec) / rec : 0.0;
                hPctDiff->SetBinContent(i, pct);
                hPctDiff->SetBinError(i, 0.0);
                maxAbsPct = std::max(maxAbsPct, std::abs(pct));
            }

            // Two-pad comparison plot: spectra on top, percent difference on bottom.
            TCanvas cComp("foldingClosure", "Folding closure check", 750, 650);
            TPad *pTop = new TPad("pTop", "", 0.0, 0.30, 1.0, 1.0);
            pTop->SetTopMargin(0.08);
            pTop->SetBottomMargin(0.02);
            pTop->SetLeftMargin(0.14);
            pTop->SetRightMargin(0.05);
            pTop->Draw();
            pTop->cd();

            hRec->SetStats(false);
            hRec->SetTitle("Coherent " + observable + " closure (" + responseLabel + " slope);;Weighted pairs");
            hRec->SetLineColor(kBlack);
            hRec->SetMarkerColor(kBlack);
            hRec->SetMarkerStyle(20);
            hRec->SetLineWidth(2);
            hRec->GetXaxis()->SetLabelSize(0);
            hRec->GetYaxis()->SetTitleSize(0.05);
            hRec->GetYaxis()->SetLabelSize(0.045);
            hRec->GetYaxis()->SetRangeUser(0.0, 1.25 * std::max(hRec->GetMaximum(), hFolded->GetMaximum()));
            hRec->Draw("E1");

            hFolded->SetLineColor(kRed + 1);
            hFolded->SetMarkerColor(kRed + 1);
            hFolded->SetMarkerStyle(24);
            hFolded->SetMarkerSize(1.2);
            hFolded->SetLineWidth(2);
            hFolded->SetLineStyle(2);
            hFolded->Draw("E1 SAME");

            TLegend leg(0.58, 0.72, 0.92, 0.88);
            leg.SetBorderSize(0);
            leg.SetFillStyle(0);
            leg.AddEntry(hRec, "Direct MC", "lep");
            leg.AddEntry(hFolded, "Folded MC", "lep");
            leg.Draw();

            cComp.cd();
            TPad *pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, 0.30);
            pBot->SetTopMargin(0.03);
            pBot->SetBottomMargin(0.32);
            pBot->SetLeftMargin(0.14);
            pBot->SetRightMargin(0.05);
            pBot->SetGridy(true);
            pBot->Draw();
            pBot->cd();

            double yLim = std::max(1.0, 1.3 * maxAbsPct);
            hPctDiff->SetStats(false);
            hPctDiff->SetTitle(";" + recoAxis + ";(Fold - Rec) / Rec (%)");
            hPctDiff->SetMarkerColor(kRed + 1);
            hPctDiff->SetMarkerStyle(20);
            hPctDiff->GetYaxis()->SetRangeUser(-yLim, yLim);
            hPctDiff->GetYaxis()->SetNdivisions(505);
            hPctDiff->GetYaxis()->CenterTitle(true);
            hPctDiff->GetYaxis()->SetTitleSize(0.10);
            hPctDiff->GetYaxis()->SetTitleOffset(0.60);
            hPctDiff->GetYaxis()->SetLabelSize(0.10);
            hPctDiff->GetXaxis()->SetTitleSize(0.12);
            hPctDiff->GetXaxis()->SetLabelSize(0.11);
            hPctDiff->Draw("P");

            TLine zeroLine(recoEdges[0], 0.0, recoEdges[nReco], 0.0);
            zeroLine.SetLineStyle(2);
            zeroLine.SetLineColor(kGray + 2);
            zeroLine.Draw("SAME");

            cComp.Print(plotName + "_closure.pdf");
            cComp.Print(plotName + "_closure.png");

            // Save the weighted counts, normalized matrices and their covariances.
            dir->cd();
            hFolded->Write();
            hPctDiff->Write();
            hGen->Write();
            hRec->Write();
            hResponse->Write();
            hResponseNorm->Write();
            hMigration->Write();
            hSelectedTruth->Write();
            hEfficiency->Write();
            hMiss.Write();
            hFeedIn.Write();
            hRecoAll.Write();
            fullCov.Write();
            migrationCov.Write();

            // Plot the cell probabilities. Each panel has its own color scale.
            TCanvas canvas("foldingMatrices", "Coherent pair pT", 1200, 520);
            canvas.Divide(2, 1);
            gStyle->SetPaintTextFormat(".3g");
            canvas.cd(1)->SetRightMargin(0.16);
            hResponseNorm->SetStats(false);
            hResponseNorm->Draw("COLZ TEXT");
            canvas.cd(2)->SetRightMargin(0.16);
            hMigration->SetStats(false);
            hMigration->Draw("COLZ TEXT");
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");

        }
    }
}
