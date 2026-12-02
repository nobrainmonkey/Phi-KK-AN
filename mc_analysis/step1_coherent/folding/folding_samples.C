// From mc_analysis/step1_coherent/folding/: root -l -b -q folding_samples.C
// Compare just the fitted rho and phi pT slopes for both the response and test samples.
#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TParameter.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

void folding_samples(double customSlopeB = -1)
{
    // Open the minitree. Source entry numbering restarts in each embedding file.
    TFile input("../../efficiencies/minitree/minitree.root", "READ");
    TTree *tree = input.Get<TTree>("mc");
    if (!tree) return;
    // Read only the minitree branches used by these two projections.
    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"entry", "sample", "w", "mc_pt", "mc_y",
                               "mc_vz", "rc_pt", "rc_y", "rc_mass", "rc_both",
                               "rc_same_vertex", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim",
                               "n_prim_sum", "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit",
                               "bbc_east", "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    Long64_t sourceEntry;
    tree->SetBranchAddress("entry", &sourceEntry);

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

    // Replace the previous outputs for this macro on each run.
    const TString name = "folding_samples";
    TFile output(name + ".root", "RECREATE");
    if (output.IsZombie()) return;

    // Slopes in (GeV/c)^-2 from b_pt_weight_scan_analysis_bins.root and b_rho_fit.root.
    const double rho = 410.6249149276;
    const double phi = 357.0502597385;
    double slopes[] = {phi, rho};
    const char *labels[] = {"Phi best", "Rho best"};
    const char *tags[] = {"phi_best", "rho_best"};
    int cases = 2;
    if (customSlopeB >= 0) {
        cases = 1;
        slopes[0] = customSlopeB;
        labels[0] = "Custom";
        tags[0] = "custom";
    }

    // Both projections use the same selections, event weights and folding calculation.
    const double ptTruthEdges[] = {0, 0.030, 0.050, 0.065, 0.100, 0.150};
    const double ptRecoEdges[] = {0, 0.030, 0.050, 0.065, 0.100};
    const double yTruthEdges[] = {-0.55, -0.50, -0.25, 0.25, 0.50, 0.55};
    const double yRecoEdges[] = {-0.50, -0.25, 0.25, 0.50};
    // Build each response with its fitted pT slope. Keep the original rho keys at the file root.
    for (int model = 0; model < 2; ++model) {
        const bool phiResponse = model == 1;
        const double slopeA = phiResponse ? phi : rho;
        const char *responseLabel = phiResponse ? "phi" : "rho";
        TDirectory *group = phiResponse ? output.mkdir("phi_response") : &output;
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
            const TString plotName = name + (phiResponse ? "_phi" : "") + (rapidity ? "_y" : "");
            std::printf("\nCoherent %s, %s response\n", observable.Data(), responseLabel);

            // Book the response counts once for A, and the three B histograms per slope.
            TH1D genA("hGenA", "Generated A", nTruth, truthEdges);
            TH2D countsA("hCountsA", "Selected A;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
            genA.Sumw2(); countsA.Sumw2();
            TParameter<double>("slopeA",slopeA).Write();
            TH1D *genB[2], *recB[2];
            TH2D *countsB[2];
            // Cross-products of weights from the same B events give the covariance with the rho case.
            double sharedGen[2][nTruth+2] = {};
            const int maxRecoBins = 4; // four pT bins or three rapidity bins
            double sharedSelected[2][maxRecoBins+2][nTruth+2] = {};
            for (int c = 0; c < cases; ++c) {
                TParameter<double>(Form("slopeB_%s",tags[c]),slopes[c]).Write();
                genB[c] = new TH1D(Form("hGenB_%s",tags[c]),"Generated B",nTruth,truthEdges);
                recB[c] = new TH1D(Form("hRecB_%s",tags[c]),"Direct B;" + recoAxis + ";Weighted MC yield",nReco,recoEdges);
                countsB[c] = new TH2D(Form("hCountsB_%s",tags[c]),"Selected B;" + recoAxis + ";" + truthAxis,nReco,recoEdges,nTruth,truthEdges);
                genB[c]->Sumw2(); recB[c]->Sumw2(); countsB[c]->Sumw2();
            }

            // Select the truth Vz window and restrict the generated variable integrated over.
            for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
                tree->GetEntry(entry);
                if (sample != 0 || std::abs(mcVz + 5) > 45) continue;
                if (rapidity ? mcPt > 0.1 : std::abs(mcY) >= 0.5) continue;
                double pt = mcPt;
                // Include float-rounded endpoints in the outer generator bins.
                double truthValue = mcPt;
                if (rapidity) {
                    truthValue = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[nTruth], 0.));
                } else if (mcPt == 0.15f) {
                    truthValue = std::nextafter(ptTruthEdges[nTruth], 0.);
                }
                double recoValue = rapidity ? rcY : rcPt;
                double commonWeight = eventWeight * pt * (1 - 0.914 * std::exp(-pt * pt / (2 * 0.02053 * 0.02053)));

                // Use the same coherent reconstructed selection for A and every B weight.
                bool selected = rcBoth && sameVertex && vertexTracks == 2 && primaryTracks == 2 &&
                                vertices == storedVertices && !bbcEast && !bbcWest &&
                                std::abs(vz + 5) <= 45 && std::hypot(vx,vy) <= 5 &&
                                hitsPlus >= 21 && hitsMinus >= 21 && std::abs(rcY) < 0.5 &&
                                rcPt <= 0.1 && rcMass > 1.00 && rcMass < 1.04;

                // Even source entries build the response for the chosen A slope.
                if (sourceEntry % 2 == 0) {
                    double weight = commonWeight * std::exp(-slopeA * pt * pt);
                    genA.Fill(truthValue,weight);
                    if (selected) countsA.Fill(recoValue,truthValue,weight);
                    continue;
                }

                // Reweight the same odd entries for every B spectrum.
                double rhoWeight = commonWeight * std::exp(-rho * pt * pt);
                for (int c = 0; c < cases; ++c) {
                    double weight = commonWeight * std::exp(-slopes[c] * pt * pt);
                    genB[c]->Fill(truthValue,weight);
                    int j = genB[c]->FindFixBin(truthValue);
                    sharedGen[c][j] += weight * rhoWeight;
                    if (selected) {
                        recB[c]->Fill(recoValue,weight);
                        int i = recB[c]->FindFixBin(recoValue);
                        sharedSelected[c][i][j] += weight * rhoWeight;
                        countsB[c]->Fill(recoValue,truthValue,weight);
                    }
                }
            }

            // Build R_A(i,j) using all of A's generated pairs in truth bin j.
            TH2D response(countsA);
            response.SetNameTitle("hResponseA", "Response A;" + recoAxis + ";" + truthAxis);
            response.Reset();
            for (int j = 1; j <= nTruth; ++j) {
                double generated = genA.GetBinContent(j);
                if (generated <= 0) { std::printf("Empty A truth bin %d\n", j); return; }
                for (int i = 1; i <= nReco; ++i) {
                    double p = countsA.GetBinContent(i,j) / generated;
                    // Selected and remaining events are disjoint; each variance is a sum of w squared.
                    double selectedVar = std::pow(countsA.GetBinError(i,j), 2);
                    double remainingVar = std::pow(genA.GetBinError(j), 2) - selectedVar;
                    double var = (1-p)*(1-p)*selectedVar + p*p*remainingVar;
                    response.SetBinContent(i,j,p);
                    response.SetBinError(i,j,std::sqrt(var) / generated);
                }
            }

            // Fold each B spectrum, then compare to its directly reconstructed yield.
            TH1D *folded[2], *ratio[2];
            for (int c = 0; c < cases; ++c) {
                folded[c] = new TH1D(Form("hFoldedB_%s",tags[c]),"Folded B",nReco,recoEdges);
                ratio[c] = new TH1D(Form("hClosureRatio_%s",tags[c]),"Closure;" + recoAxis + ";Folded / direct",nReco,recoEdges);
                std::printf("%s, b = %.4f\n",labels[c],slopes[c]);
                for (int i = 1; i <= nReco; ++i) {
                    double prediction = 0, predictionVar = 0, sharedCov = 0;
                    for (int j = 1; j <= nTruth; ++j) {
                        double p = response.GetBinContent(i,j);
                        double g = genB[c]->GetBinContent(j);
                        prediction += p * g;
                        predictionVar += std::pow(g * response.GetBinError(i,j), 2)
                                       + std::pow(p * genB[c]->GetBinError(j), 2);
                        // B's direct count and B's truth include some of the same events.
                        sharedCov += p * std::pow(countsB[c]->GetBinError(i,j), 2);
                    }
                    folded[c]->SetBinContent(i,prediction);
                    folded[c]->SetBinError(i,std::sqrt(predictionVar));
                    double direct = recB[c]->GetBinContent(i);
                    if (direct <= 0) { std::printf("Empty B reconstructed bin %d\n", i); return; }
                    double r = prediction / direct;
                    double var = predictionVar + std::pow(r * recB[c]->GetBinError(i), 2) - 2*r*sharedCov;
                    ratio[c]->SetBinContent(i,r);
                    ratio[c]->SetBinError(i,std::sqrt(std::max(0., var)) / direct);
                    std::printf("%.3f-%.3f  folded/direct = %.5f +/- %.5f\n",
                                recoEdges[i-1], recoEdges[i], r, ratio[c]->GetBinError(i));
                }
            }

            // Measure the change in closure from the rho-weighted B control, in percentage points.
            // Each slope uses the same A response and the same B events as the control.
            for (int c = 0; cases == 2 && c < 1; ++c) {
                const int ref = 1;
                TH1D *shift = new TH1D(Form("hShiftFromRho_%s",tags[c]),
                                       "Closure change;" + recoAxis + ";Percentage points",nReco,recoEdges);
                for (int i = 1; i <= nReco; ++i) {
                    double r = ratio[c]->GetBinContent(i), r0 = ratio[ref]->GetBinContent(i);
                    double cov = 0;
                    for (int j = 1; j <= nTruth; ++j) {
                        double p = response.GetBinContent(i,j);
                        // Shared A response uncertainty, then shared B truth and selected counts.
                        cov += std::pow(response.GetBinError(i,j),2) * genB[c]->GetBinContent(j) * genB[ref]->GetBinContent(j);
                        double selected = sharedSelected[c][i][j];
                        cov += p*p*(sharedGen[c][j]-selected) + (p-r)*(p-r0)*selected;
                    }
                    cov /= recB[c]->GetBinContent(i) * recB[ref]->GetBinContent(i);
                    double var = std::pow(ratio[c]->GetBinError(i),2) + std::pow(ratio[ref]->GetBinError(i),2) - 2*cov;
                    shift->SetBinContent(i,100*(r-r0));
                    shift->SetBinError(i,100*std::sqrt(std::max(0.,var)));
                }
            }

            // Each row shows the direct and folded yields on the left and their ratio on the right.
            TCanvas canvas("closure","Coherent folding closure",960,300*cases);
            canvas.Divide(2,cases);
            TLine unity(recoEdges[0],1,recoEdges[nReco],1);
            unity.SetLineStyle(2);
            // Show zero and unity on a common scale, allowing room for larger custom-slope errors.
            double ratioMax = 2.0;
            for (int c = 0; c < cases; ++c)
                for (int i = 1; i <= nReco; ++i)
                    ratioMax = std::max(ratioMax, 1.1*(ratio[c]->GetBinContent(i) + ratio[c]->GetBinError(i)));
            for (int c = 0; c < cases; ++c) {
                canvas.cd(2*c+1);
                recB[c]->SetTitle(Form("%s, b_{B} = %.1f",labels[c],slopes[c]));
                recB[c]->SetStats(false);
                recB[c]->SetMinimum(0);
                recB[c]->SetMaximum(1.34*std::max(recB[c]->GetMaximum(),folded[c]->GetMaximum()));
                recB[c]->SetMarkerStyle(20);
                recB[c]->Draw("E1");
                folded[c]->SetLineColor(kRed+1);
                folded[c]->SetLineWidth(2);
                folded[c]->Draw("HIST SAME");
                TLegend legend(0.13,0.72,0.65,0.88);
                legend.SetBorderSize(0);
                legend.AddEntry(recB[c],"Direct B","lep");
                legend.AddEntry(folded[c],Form("Folded with %s response", responseLabel),"l");
                legend.DrawClone();

                // Use a common ratio scale for the best-fit cases.
                canvas.cd(2*c+2);
                ratio[c]->SetStats(false);
                ratio[c]->SetTitle(Form("%s closure: %s",labels[c],observable.Data()));
                ratio[c]->SetMarkerStyle(20);
                ratio[c]->SetMinimum(0.0);
                ratio[c]->SetMaximum(ratioMax);
                ratio[c]->Draw("E1");
                unity.DrawClone("SAME");

                // Center each label on its bin and stagger neighboring labels for readability.
                TLatex label;
                label.SetTextFont(42);
                label.SetTextSize(0.043);
                for (int i = 1; i <= nReco; ++i) {
                    double value = ratio[c]->GetBinContent(i);
                    double error = ratio[c]->GetBinError(i);
                    double gap = 0.045 * ratioMax;
                    bool above = (i % 2 == 1);
                    double y = above ? value + error + gap : value - error - gap;
                    label.SetTextAlign(above ? 21 : 23);
                    label.DrawLatex(ratio[c]->GetBinCenter(i), y,
                                    Form("%.3f #pm %.3f", value, error));
                }
            }
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");
            dir->Write();
        }
    }
}
