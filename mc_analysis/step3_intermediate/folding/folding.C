#include "../Intermediate.h"
// From mc_analysis/step3_intermediate/folding/:
//   root -l -b -q folding.C
//   root -l -b -q 'folding.C("equal_pt2")'
//   root -l -b -q 'folding.C("nominal",true)'  best_b only, after the scan
// Same observables and axes as step2_incoherent. The top directory uses the
// combined phi spectrum. flat_response/ uses the same events flat in pair pT.
// hMigration is conditional on truth bin and selection. The two outer truth
// bins capture migration across 0.1 and 0.3. hFeedIn accounts for other cuts.
#include "FoldingEvents.h"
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

void folding(TString variation = "nominal", bool bestB = false)
{
    if (variation != "nominal" && variation != "equal_pt2")
        throw std::invalid_argument("Choose nominal or equal_pt2");
    const TString folder = variation == "equal_pt2" ? "equal_pt2/" : "";
    const double split = Intermediate::splitPt(variation);
    const int models = bestB ? 1 : 2, projections = bestB ? 1 : 2;
    CombinedPt combined;
    combined.load(bestB ? "../"+folder+"b_pt_weight_scan_analysis_bins.root" : TString(""),split);
    TFile input("../../efficiencies/minitree/minitree.root", "READ");
    TTree *tree = input.Get<TTree>("mc");
    if (!tree) {
        std::printf("Could not open tree mc in %s\n", input.GetName());
        return;
    }

    TFile data("../../../results/intermediate/output/" + variation + "/yield_2d/yield_2d.root", "READ");
    TH1D *signalPt = data.Get<TH1D>("proj_pt_sub");
    TH1D *signalY  = data.Get<TH1D>("proj_y_sub");
    if (!signalPt || !signalY) {
        std::printf("Missing the intermediate measured signal spectra\n");
        return;
    }

    if (variation == "equal_pt2" && gSystem->AccessPathName(variation) && gSystem->mkdir(variation, true) != 0)
        throw std::runtime_error("Cannot create equal_pt2 directory");
    const TString outName = folder + (bestB ? "folding_best_b" : "folding");
    TFile output(outName + ".root", "RECREATE");
    if (output.IsZombie()) return;
    output.cd();
    signalPt->Write("hDataPt");
    if (!bestB) signalY->Write("hDataY");

    const double ptTruthEdges[] = {0., 0.10, split, 0.30, 1.};
    const double ptRecoEdges[]  = {0.10, split, 0.30};
    const double yTruthEdges[]  = {-0.55, -0.50, 0.50, 0.55};
    const double yRecoEdges[]   = {-0.50, 0.50};
    if (signalPt->GetNbinsX() != 2 || signalY->GetNbinsX() != 1)
        throw std::runtime_error("Wrong number of measured bins");
    for (int b = 0; b <= 2; ++b)
        if (std::abs(signalPt->GetBinLowEdge(b+1) - ptRecoEdges[b]) > 1e-12)
            throw std::runtime_error("Different data and response pT edges");

    const char *labels[] = {bestB ? "scan minimum" : "combined", "flat p_{T}"};
    TDirectory *dirs[2][2];
    TH1D *hGen[2][2], *hRec[2][2], *hMiss[2][2], *hFeedIn[2][2], *hRecoAll[2][2];
    TH2D *hResponse[2][2], *crossGen[2][2];

    for (int m = 0; m < models; ++m) {
        TDirectory *group = (m == 1) ? output.mkdir("flat_response") : &output;
        for (int proj = 0; proj < projections; ++proj) {
            const bool rapidity = (proj == 1);
            const int nTruth = rapidity ? 3 : 4;
            const int nReco  = rapidity ? 1 : 2;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
            const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";

            dirs[m][proj] = rapidity ? group->mkdir("rapidity") : group;
            dirs[m][proj]->cd();
            if (m == 0) {
                const char *keys[] = {"A_coh", "R", "suppression_c", "suppression_s", "A_inc", "slopeB"};
                for (int i = 0; i < 6; ++i) TParameter<double>(keys[i], combined.par[i]).Write();
            }

            hGen[m][proj]      = new TH1D(rapidity ? "hYGen" : "hPtGen", "Generated;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            hRec[m][proj]      = new TH1D(rapidity ? "hYRec" : "hPtRec", "Reconstructed;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hResponse[m][proj] = new TH2D("hResponse", "Response;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
            hMiss[m][proj]     = new TH1D("hMiss", "Generated in acceptance, missed;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            hFeedIn[m][proj]   = new TH1D("hFeedIn", "Selected from outside truth acceptance;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hRecoAll[m][proj]  = new TH1D("hRecoAll", "All selected pairs;" + recoAxis + ";Weighted pairs", nReco, recoEdges);

            // With fractional PID, Cov(selected cell, generated) = sum w^2 pid_p.
            crossGen[m][proj] = (TH2D *)hResponse[m][proj]->Clone("hResponseGenCov");
            crossGen[m][proj]->SetTitle("Cell covariance with generated denominator");
            hGen[m][proj]->Sumw2();
            hRec[m][proj]->Sumw2();
            hResponse[m][proj]->Sumw2();
            hMiss[m][proj]->Sumw2();
            hFeedIn[m][proj]->Sumw2();
            hRecoAll[m][proj]->Sumw2();
        }
    }

    // Single pass over the minitree for the requested models and projections
    forEachPair(tree, combined, [&](Long64_t, bool selected, bool inTruthPt, double truthPt,
                    double recoPt, const double *wModel, double pidP, bool inTruthY, double mcY, double rcY) {
        double truthY = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[3], 0.));

        for (int m = 0; m < models; ++m) {
            double wt = wModel[m];          // generated weight
            double wtPass = wt * pidP;       // selected pair that passes the PID
            double wtFail = wt * (1 - pidP); // selected pair that fails the PID: counted as missed

            // pT projection (proj = 0)
            if (selected) hRecoAll[m][0]->Fill(recoPt, wtPass);
            if (!inTruthPt) {
                if (selected) hFeedIn[m][0]->Fill(recoPt, wtPass);
            } else {
                hGen[m][0]->Fill(truthPt, wt);
                if (!selected) {
                    hMiss[m][0]->Fill(truthPt, wt);
                } else {
                    hRec[m][0]->Fill(recoPt, wtPass);
                    hResponse[m][0]->Fill(recoPt, truthPt, wtPass);
                    crossGen[m][0]->Fill(recoPt, truthPt, wtPass * wt);
                    hMiss[m][0]->Fill(truthPt, wtFail);
                }
            }

            // rapidity projection (proj = 1)
            if (bestB) continue;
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
                    crossGen[m][1]->Fill(rcY, truthY, wtPass * wt);
                    hMiss[m][1]->Fill(truthY, wtFail);
                }
            }
        }
    });

    // Normalize responses, compute MC covariances, verify closure, plot and save
    gStyle->SetOptStat(0);
    for (int m = 0; m < models; ++m) {
        for (int proj = 0; proj < projections; ++proj) {
            const bool rapidity = (proj == 1);
            const int nTruth = rapidity ? 3 : 4;
            const int nReco  = rapidity ? 1 : 2;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
            const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";
            const TString observable = rapidity ? "pair rapidity" : "pair p_{T}";
            const TString plotName = outName + (m == 1 ? "_flat_pt" : "") + (rapidity ? "_y" : "");

            dirs[m][proj]->cd();
            TH2D *hRespNorm = (TH2D *)hResponse[m][proj]->Clone("hResponseNorm");
            TH2D *hMig      = (TH2D *)hResponse[m][proj]->Clone("hMigration");
            hRespNorm->SetTitle(Form("Response including efficiency (%s)", labels[m]));
            hMig->SetTitle(Form("Migration among selected pairs (%s)", labels[m]));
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
                double e = selected / generated;
                double cross = crossGen[m][proj]->Integral(1, nReco, j, j);
                double var = selVar - 2 * e * cross + e * e * genVar;
                hEfficiency->SetBinError(j, std::sqrt(std::max(0., var)) / generated);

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
                        double ci = crossGen[m][proj]->GetBinContent(i, j);
                        double ck = crossGen[m][proj]->GetBinContent(k, j);
                        double covR = (diag - rk * ci - ri * ck + ri * rk * genVar) / (generated * generated);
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
            crossGen[m][proj]->Write();
            fullCov.Write();
            migrationCov.Write();

            // Plot response & migration matrices
            TCanvas canvas(Form("cMat_%d_%d", m, proj), "Intermediate " + observable, 1280, 560);
            canvas.Divide(2, 1);
            gStyle->SetPaintTextFormat(".3g");
            canvas.cd(1)->SetRightMargin(0.16);
            hRespNorm->SetMarkerSize(1.2);
            hRespNorm->Draw("COLZ TEXT");
            canvas.cd(2)->SetRightMargin(0.16);
            hMig->SetMarkerSize(1.2);
            hMig->Draw("COLZ TEXT");
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");

            std::printf("Intermediate %s (%s): diagonal migration =", observable.Data(), labels[m]);
            for (int b = 1; b <= nReco; ++b) std::printf(" %.3f", hMig->GetBinContent(b, b + 1));
            std::printf("\n");
        }
    }
    output.Close();
}
