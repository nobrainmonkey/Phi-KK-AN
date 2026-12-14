// Run from results/intermediate/:   root -l -b -q 'step19_cross_section.C("nominal")'
//
// STEP 19. Cross sections of intermediate phi photoproduction: d(sigma)/dpT, d(sigma)/dpT^2.
//
//                          N_corrected (bin)
//     sigma (bin) = ---------------------------------------
//                   eps_Vz * eps_BBC * f_Nprim * L * BR
//
//     N_corrected   phi -> K+ K- produced in the bin, inside the vertex window: the yield S of
//                   the bin corrected for the efficiency of the selection and the bin migration.
//                   The kaon PID efficiency, from data, is inside this correction: every selected
//                   MC pair carries the weight pid_p                                   (steps 12, 13)
//     eps_Vz        fraction of the luminous region inside the vertex window           (step 7)
//     eps_BBC       BBC veto efficiency, from intermediate rho (1 if the veto is off)      (step 8)
//     f_Nprim       data / MC factor of the N_prim == 2 cut (1 if the cut is off)      (step 9)
//     L             integrated luminosity [ub^-1]                                      (step 10)
//     BR            branching ratio phi -> K+ K-                                       (cuts.h)
//
//     d(sigma)/dpT    = sigma (pT bin) / (pT_high - pT_low)             |y| < cutPairYMax
//     d(sigma)/dpT^2  = sigma (pT bin) / (pT_high^2 - pT_low^2)         |y| < cutPairYMax
//
// N_corrected is made in four ways, two yields times two corrections, and all four are saved:
//     yield        "sideband"   projection of the 2-D cells, S = W_win - R W_out   (step 5)
//                  "binfit"     mass fit in the 1-D bin                            (step 6)
//     correction   "binbybin"   N_corrected = S / [rc/mc]                          (step 16)
//                  "unfolding"  iterative unfolding with the response matrix       (step 18)
// The histograms are named  <quantity>_<yield>_<correction>,  for example dsigma_dpt_sideband_binbybin.
// Unsuffixed spectra use the method selected in cuts.h (nominal: sideband, one unfolding iteration).
// Step 18 provides both corrected yields. Its unfolded covariance includes the common R
// and migration at fixed response. Bin-by-bin errors include efficiency statistics, with
// only the common R contributing off diagonal, as in the main sample.
// Store cov_dsigma_dpt and cov_dsigma_dpt2 for each method and the nominal result.
// Statistical errors only. No further PID, feed-in, or mass-window correction.
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"
#include "CombinedPt.h"

// Read only the local outputs of this variation.
double readParameter(TString fileName, const char *name)
{
    TFile file(fileName, "READ");
    auto p = file.Get<TParameter<double>>(name);
    if (!p || !std::isfinite(p->GetVal()))
        throw std::runtime_error(Form("Missing or invalid %s in %s", name, fileName.Data()));
    return p->GetVal();
}

TH1D *readPt(TDirectory &file, TString name)
{
    auto h = file.Get<TH1D>(name);
    if (!h || h->GetNbinsX() != nPtBins)
        throw std::runtime_error(Form("Missing or incompatible %s in %s", name.Data(), file.GetName()));
    for (int k = 0; k <= nPtBins; k++)
        if (std::abs(h->GetBinLowEdge(k + 1) - ptEdges[k]) > 1e-12)
            throw std::runtime_error(Form("Mismatched pT bins in %s", name.Data()));
    return h;
}

void step19_cross_section(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "cross_section");
    TString base = "output/" + variation + "/";

    // ---------------------------------------------------------------------------------
    // Factors
    // ---------------------------------------------------------------------------------
    double epsVz = readParameter(base + "vz_efficiency/vz_efficiency.root", "eps_vz");
    double epsBbc = readParameter(base + "bbc_efficiency/bbc_efficiency.root", "eps_bbc");
    double fNprim = readParameter(base + "nprim_factor/nprim_factor.root", "f_nprim");
    double lumi = readParameter(base + "luminosity/luminosity.root", "lumi_nominal"); // ub^-1
    if (cutBbcVeto == 0) epsBbc = 1;    // no BBC veto in data and MC: nothing to correct
    if (!cutRequireNPrim2) fNprim = 1;  // no N_prim cut in data and MC: nothing to correct

    // Everything that divides the corrected yield, in ub^-1; 1000 ub = 1 mb.
    double denominator = epsVz * epsBbc * fNprim * lumi * branchingRatio;
    if (!(epsVz > 0 && epsBbc > 0 && fNprim > 0 && lumi > 0 && branchingRatio > 0))
        throw std::runtime_error("Invalid cross-section normalisation");
    double toMb = 1.0 / denominator / 1000.0;

    // ---------------------------------------------------------------------------------
    // Inputs: the two yields, the bin-by-bin efficiency, the unfolded yields
    // ---------------------------------------------------------------------------------
    const char *yieldName[2] = {"sideband", "binfit"};          // index y
    const char *correctionName[2] = {"binbybin", "unfolding"};  // index c
    TFile data(base + "yield_2d/yield_2d.root", "READ");
    TFile fits(base + "yield_1d/yield_1d.root", "READ");
    TFile efficiency(base + "mc_efficiency/mc_efficiency" + PhiPt::tag[priorIndex] + ".root", "READ");
    TFile file18(base + "unfolding/unfolding.root", "READ");
    TDirectory *folder = priorIndex ? file18.GetDirectory(PhiPt::folder[priorIndex]) : &file18;
    if (!folder) throw std::runtime_error("Missing matched step 18 prior");
    TDirectory &unfolded = *folder;
    TH1D *yieldPt[2] = {readPt(data, "proj_pt_sub"), readPt(fits, "yield_pt_fit")};
    auto effPt = readPt(efficiency, "eff_pt");
    auto wOutPt = readPt(data, "proj_pt_wout");
    auto sigmaR = data.Get<TParameter<double>>("R_sigma");
    auto iterations = unfolded.Get<TParameter<int>>("nIter");
    auto feedIn = unfolded.Get<TParameter<int>>("applyFeedIn");
    auto shape = unfolded.Get<TNamed>("ptShape");
    auto effShape = efficiency.Get<TNamed>("ptShape");
    if (!sigmaR || !iterations || iterations->GetVal() != unfoldIterations || !feedIn || !feedIn->GetVal() ||
        !shape || !effShape || TString(shape->GetTitle()) != PhiPt::label(priorIndex) ||
        TString(effShape->GetTitle()) != PhiPt::label(priorIndex))
        throw std::runtime_error("Check step 05 R and matched step 16/18 shapes, iterations and feed-in");

    gROOT->cd();
    double pt2Edges[nPtBins + 1];
    for (int k = 0; k <= nPtBins; k++) pt2Edges[k] = ptEdges[k] * ptEdges[k];

    TH1D *correctedPt[2][2], *dSigmaDPt[2][2], *dSigmaDPt2[2][2];
    TH2D *covPt[2][2], *covPt2[2][2];
    double totalFromPt[2][2], totalFromPtError[2][2];
    double fromR[nPtBins];
    for (int i = 1; i <= nPtBins; i++)
    {
        if (!(effPt->GetBinContent(i) > 0)) throw std::runtime_error("Zero pT efficiency");
        fromR[i-1] = wOutPt->GetBinContent(i) * sigmaR->GetVal() / effPt->GetBinContent(i);
    }
    for (int y = 0; y < 2; y++)
    {
        auto cov = unfolded.Get<TH2D>(Form("cov_pt_%s", yieldName[y]));
        if (!cov || cov->GetNbinsX() != nPtBins || cov->GetNbinsY() != nPtBins)
            throw std::runtime_error("Missing step 18 covariance");
        for (int c = 0; c < 2; c++)
        {
            TString tag = Form("_%s_%s", yieldName[y], correctionName[c]);
            auto counts = readPt(unfolded, Form("%scorrected_pt_%s", c ? "" : "bbb_", yieldName[y]));
            correctedPt[y][c] = (TH1D *)counts->Clone("corrected_pt" + tag);
            dSigmaDPt[y][c] = new TH1D("dsigma_dpt" + tag, ";pair p_{T} [GeV/c];d#sigma/dp_{T} [mb/(GeV/c)]", nPtBins, ptEdges);
            dSigmaDPt2[y][c] = new TH1D("dsigma_dpt2" + tag, ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]", nPtBins, pt2Edges);
            covPt[y][c] = new TH2D("cov_dsigma_dpt" + tag, "Statistical covariance of d#sigma/dp_{T};p_{T} [GeV/c];p_{T} [GeV/c]",
                                   nPtBins, ptEdges, nPtBins, ptEdges);
            covPt2[y][c] = new TH2D("cov_dsigma_dpt2" + tag, "Statistical covariance of d#sigma/dp_{T}^{2};p_{T}^{2} [(GeV/c)^{2}];p_{T}^{2} [(GeV/c)^{2}]",
                                    nPtBins, pt2Edges, nPtBins, pt2Edges);
            double total = 0, totalError2 = 0;
            for (int i = 1; i <= nPtBins; i++)
            {
                double sigma = counts->GetBinContent(i) * toMb;
                double error = counts->GetBinError(i) * toMb;
                if (!std::isfinite(sigma) || !(error > 0)) throw std::runtime_error("Invalid corrected pT yield");
                if (!c && std::abs(counts->GetBinContent(i) - yieldPt[y]->GetBinContent(i) / effPt->GetBinContent(i)) > 1e-8)
                    throw std::runtime_error("Step 18 bin-by-bin yield differs from data / efficiency");
                double width = dSigmaDPt[y][c]->GetBinWidth(i);
                double width2 = dSigmaDPt2[y][c]->GetBinWidth(i);
                dSigmaDPt[y][c]->SetBinContent(i, sigma / width);
                dSigmaDPt[y][c]->SetBinError(i, error / width);
                dSigmaDPt2[y][c]->SetBinContent(i, sigma / width2);
                dSigmaDPt2[y][c]->SetBinError(i, error / width2);
                total += sigma;
                for (int j = 1; j <= nPtBins; j++)
                {
                    // The shared R is already in both diagonals and in the full unfolded matrix.
                    double v = 0;
                    if (c) v = cov->GetBinContent(i, j);
                    else if (i == j) v = std::pow(counts->GetBinError(i), 2);
                    else if (y == 0) v = fromR[i-1] * fromR[j-1];
                    double covMb = v * toMb * toMb;
                    if (!std::isfinite(covMb) || (i == j && std::abs(covMb - error * error) > 1e-12))
                        throw std::runtime_error("Inconsistent pT covariance");
                    covPt[y][c]->SetBinContent(i, j, covMb / (width * dSigmaDPt[y][c]->GetBinWidth(j)));
                    covPt2[y][c]->SetBinContent(i, j, covMb / (width2 * dSigmaDPt2[y][c]->GetBinWidth(j)));
                    totalError2 += covMb;
                }
            }
            if (!(totalError2 > 0)) throw std::runtime_error("Invalid integrated variance");
            totalFromPt[y][c] = total;
            totalFromPtError[y][c] = std::sqrt(totalError2);
        }
    }

    // Print and write the numbers
    // ---------------------------------------------------------------------------------
    FILE *summary = fopen(outDir + "cross_section.txt", "w");
    if (!summary) throw std::runtime_error("Cannot write cross_section.txt");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Cross sections, %s phi -> K+K-, variation %s. Statistical errors only.\n", sampleName, variation.Data());
        fprintf(out, "eps_PID  is inside the correction (the weight pid_p on the MC pairs)\n");
        fprintf(out, "eps_Vz   = %.4f\n", epsVz);
        fprintf(out, "eps_BBC  = %.4f   (BBC veto: %s)\n", epsBbc, bbcVetoName());
        fprintf(out, "f_Nprim  = %.4f%s\n", fNprim, cutRequireNPrim2 ? "" : "   (N_prim cut off)");
        fprintf(out, "L        = %.4f ub^-1\n", lumi);
        fprintf(out, "BR       = %.4f\n", branchingRatio);
        fprintf(out, "product  = %.4f ub^-1\n", denominator);
        fprintf(out, "# MC response and prior: %s, iterations: %d\n", shape->GetTitle(), unfoldIterations);
        fprintf(out, "THE result: yield %s, correction %s\n", yieldName[yieldMethod], correctionName[correctionMethod]);

        for (int y = 0; y < 2; y++)
        {
            for (int c = 0; c < 2; c++)
            {
                bool isResult = (y == yieldMethod && c == correctionMethod);
                fprintf(out, "\n# yield: %s, correction: %s%s\n", yieldName[y], correctionName[c], isResult ? "   <-- THE result" : "");
                fprintf(out, "pT [GeV/c]        S                 N_corrected          dsigma/dpT [mb/(GeV/c)]   dsigma/dpT^2 [mb/(GeV/c)^2]\n");
                for (int bin = 1; bin <= nPtBins; bin++)
                    fprintf(out, "%.3f - %.3f   %6.2f +- %5.2f   %8.1f +- %6.1f     %9.4f +- %7.4f       %10.4f +- %8.4f\n", ptEdges[bin - 1], ptEdges[bin],
                            yieldPt[y]->GetBinContent(bin), yieldPt[y]->GetBinError(bin), correctedPt[y][c]->GetBinContent(bin),
                            correctedPt[y][c]->GetBinError(bin), dSigmaDPt[y][c]->GetBinContent(bin), dSigmaDPt[y][c]->GetBinError(bin),
                            dSigmaDPt2[y][c]->GetBinContent(bin), dSigmaDPt2[y][c]->GetBinError(bin));
                fprintf(out, "sum of the pT bins: sigma(|y| < %g, %g < pT <= %g GeV/c) = %.4f +- %.4f mb\n", cutPairYMax, cutPairPtMin, cutPairPtMax, totalFromPt[y][c],
                        totalFromPtError[y][c]);
            }
        }
    }
    fclose(summary);

    TFile *outFile = new TFile(outDir + "cross_section.root", "RECREATE");
    if (outFile->IsZombie()) throw std::runtime_error("Cannot write cross_section.root");
    dSigmaDPt[yieldMethod][correctionMethod]->Clone("dsigma_dpt")->Write();
    dSigmaDPt2[yieldMethod][correctionMethod]->Clone("dsigma_dpt2")->Write();
    covPt[yieldMethod][correctionMethod]->Clone("cov_dsigma_dpt")->Write();
    covPt2[yieldMethod][correctionMethod]->Clone("cov_dsigma_dpt2")->Write();
    for (int y = 0; y < 2; y++)
    {
        for (int c = 0; c < 2; c++)
        {
            dSigmaDPt[y][c]->Write();
            dSigmaDPt2[y][c]->Write();
            covPt[y][c]->Write();
            covPt2[y][c]->Write();
            correctedPt[y][c]->Write();
        }
        yieldPt[y]->Write(Form("yield_pt_%s", yieldName[y]));
    }
    effPt->Write("eff_pt");
    TParameter<double>("eps_vz", epsVz).Write();
    TParameter<double>("eps_bbc", epsBbc).Write();
    TParameter<double>("f_nprim", fNprim).Write();
    TParameter<double>("lumi_nominal", lumi).Write();
    TParameter<double>("branching_ratio", branchingRatio).Write();
    // integrated cross sections [mb] of the four methods, with their statistical errors
    for (int y = 0; y < 2; y++)
        for (int c = 0; c < 2; c++)
        {
            TParameter<double>(Form("sigma_from_pt_%s_%s", yieldName[y], correctionName[c]), totalFromPt[y][c]).Write();
            TParameter<double>(Form("sigma_from_pt_%s_%s_err", yieldName[y], correctionName[c]), totalFromPtError[y][c]).Write();
        }
    TParameter<int>("yield_method", yieldMethod).Write();
    TParameter<int>("correction_method", correctionMethod).Write();
    shape->Write();
    iterations->Write();
    outFile->Close();

    // ---------------------------------------------------------------------------------
    // Plot the two pT projections in the same style as the main samples.
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1200, 600);
    canvas->Divide(2, 1);
    TH1D *(*list[2])[2] = {dSigmaDPt, dSigmaDPt2};
    const char *methodLabel[2][2] = {{"2-D sideband yield, bin by bin", "2-D sideband yield, unfolding"}, {"1-D bin fits, bin by bin", "1-D bin fits, unfolding"}};
    int openMarker[2][2] = {{24, 25}, {26, 32}};
    int otherColor[2][2] = {{kGray + 2, kGreen + 2}, {kOrange + 7, kMagenta + 1}};
    for (int pad = 0; pad < 2; pad++)
    {
        canvas->cd(pad + 1);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.06);
        gPad->SetBottomMargin(0.13);
        gPad->SetTicks(1, 1);

        // the result first, to set the frame
        TH1D *result = list[pad][yieldMethod][correctionMethod];
        result->SetMarkerStyle(20);
        result->SetMarkerSize(1.2);
        result->SetMarkerColor(kRed + 1);
        result->SetLineColor(kRed + 1);
        result->SetLineWidth(2);
        result->SetMinimum(0);
        result->SetMaximum(2.95 * result->GetMaximum());
        result->GetXaxis()->SetTitleSize(0.05);
        result->GetYaxis()->SetTitleSize(0.05);
        result->GetXaxis()->SetLabelSize(0.045);
        result->GetYaxis()->SetLabelSize(0.045);
        result->GetYaxis()->SetTitleOffset(1.4);
        result->GetXaxis()->SetTitleOffset(1.1);
        result->GetXaxis()->SetNdivisions(505);
        result->Draw("E1");

        TLegend *legend = new TLegend(0.19, 0.56, 0.80, 0.76);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(0.033);
        legend->AddEntry(result, Form("%s (result)", methodLabel[yieldMethod][correctionMethod]), "pe");
        for (int y = 0; y < 2; y++)
        {
            for (int c = 0; c < 2; c++)
            {
                if (y == yieldMethod && c == correctionMethod) continue;
                TH1D *other = list[pad][y][c];
                other->SetMarkerStyle(openMarker[y][c]);
                other->SetMarkerSize(1.0);
                other->SetMarkerColor(otherColor[y][c]);
                other->SetLineColor(otherColor[y][c]);
                other->Draw("E1 SAME");
                legend->AddEntry(other, methodLabel[y][c], "pe");
            }
        }
        result->Draw("E1 SAME");
        legend->Draw();

        TLatex text;
        text.SetNDC();
        text.SetTextFont(42);
        text.SetTextSize(0.038);
        text.DrawLatex(0.19, 0.88, "Intermediate #phi #rightarrow K^{+}K^{-}, Au+Au 200 GeV, zdcmb");
        text.DrawLatex(0.19, 0.83, Form("|y| < %g, variation: %s", cutPairYMax, variation.Data()));
        text.DrawLatex(0.19, 0.78, "statistical errors only");
    }
    canvas->Print(outDir + "cross_section.pdf");
    canvas->Print(outDir + "cross_section.png");
}
