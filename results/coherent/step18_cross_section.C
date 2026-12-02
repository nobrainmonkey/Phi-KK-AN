// Run from results/coherent/:   root -l -b -q 'step18_cross_section.C("nominal")'
//
// STEP 18. Cross sections of coherent phi photoproduction: d(sigma)/dy, d(sigma)/dpT, d(sigma)/dpT^2.
//
//                          N_corrected (bin)
//     sigma (bin) = -------------------------------------------------
//                   eps_PID * eps_Vz * eps_BBC * f_Nprim * L * BR
//
//     N_corrected   phi -> K+ K- produced in the bin, inside the vertex window: the yield S of
//                   the bin corrected for the efficiency of the selection and the bin migration
//     eps_PID       kaon PID cut (chi2_KK), from data                                  (step 15)
//     eps_Vz        fraction of the luminous region inside the vertex window           (step 7)
//     eps_BBC       BBC veto efficiency, from coherent rho (1 if the veto is off)      (step 8)
//     f_Nprim       data / MC factor of the N_prim == 2 cut (1 if the cut is off)      (step 9)
//     L             integrated luminosity [ub^-1]                                      (step 10)
//     BR            branching ratio phi -> K+ K-                                       (cuts.h)
//
//     d(sigma)/dy     = sigma (y bin)  / (y_high - y_low)               pT <= cutPairPtMax
//     d(sigma)/dpT    = sigma (pT bin) / (pT_high - pT_low)             |y| < cutPairYMax
//     d(sigma)/dpT^2  = sigma (pT bin) / (pT_high^2 - pT_low^2)         |y| < cutPairYMax
//
// N_corrected is made in four ways, two yields times two corrections, and all four are saved:
//     yield        "sideband"   projection of the 2-D cells, S = W_win - R W_out   (step 5)
//                  "binfit"     mass fit in the 1-D bin                            (step 6)
//     correction   "binbybin"   N_corrected = S / [rc/mc]                          (step 14)
//                  "unfolding"  iterative unfolding with the response matrix       (step 17)
// The histograms are named  <quantity>_<yield>_<correction>,  for example dsigma_dpt_sideband_binbybin.
// THE result, without a suffix (dsigma_dy, dsigma_dpt, dsigma_dpt2), is the combination chosen by
// yieldMethod and correctionMethod in cuts.h (coherent: sideband, unfolding; incoherent: sideband, bin by bin).
// A fifth version, the 2-D bin by bin (dsigma_*_sideband_binbybin2d), is a cross-check only.
//
// Units: mb, mb/(GeV/c), mb/(GeV/c)^2.
// Errors: statistical only (data and MC statistics). The uncertainties of the factors are
// systematic and are not included.
// The sample is the zdcmb trigger: these are cross sections with mutual neutron emission.
//
// Reads
//   output/<variation>/yield_2d/yield_2d.root               proj_pt_sub, proj_y_sub
//   output/<variation>/yield_1d/yield_1d.root               yield_pt_fit, yield_y_fit
//   output/<variation>/mc_efficiency/mc_efficiency.root     eff_pt, eff_y
//   output/<variation>/unfolding/unfolding.root             corrected_pt_<yield>, corrected_y_<yield>
//   output/<variation>/pid_efficiency/pid_efficiency.root   eps_pid
//   output/<variation>/vz_efficiency/vz_efficiency.root     eps_vz
//   output/<variation>/bbc_efficiency/bbc_efficiency.root   eps_bbc
//   output/<variation>/nprim_factor/nprim_factor.root       f_nprim
//   output/<variation>/luminosity/luminosity.root           lumi_nominal
// Writes, in output/<variation>/cross_section/
//   cross_section.root   TH1D dsigma_dy, dsigma_dpt, dsigma_dpt2 (the result) and the four named versions;
//                        corrected_pt_*, corrected_y_* (N_corrected); yield_pt_*, yield_y_*, eff_pt, eff_y
//                        as used; every factor as a TParameter
//   cross_section.txt    every bin, every method and every factor
//   cross_section.pdf    the three cross sections, the result and the other three methods
#include "TFile.h"
#include "TH1D.h"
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

// Value of a TParameter<double> stored in a file.
double readParameter(TString fileName, const char *name)
{
    TFile *file = TFile::Open(fileName);
    TParameter<double> *parameter = (TParameter<double> *)file->Get(name);
    if (!parameter)
    {
        printf("%s has no parameter %s\n", fileName.Data(), name);
        exit(1);
    }
    return parameter->GetVal();
}

void step18_cross_section(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "cross_section");
    TString base = "output/" + variation + "/";

    // ---------------------------------------------------------------------------------
    // Factors
    // ---------------------------------------------------------------------------------
    double epsPid = readParameter(base + "pid_efficiency/pid_efficiency.root", "eps_pid");
    double epsVz = readParameter(base + "vz_efficiency/vz_efficiency.root", "eps_vz");
    double epsBbc = readParameter(base + "bbc_efficiency/bbc_efficiency.root", "eps_bbc");
    double fNprim = readParameter(base + "nprim_factor/nprim_factor.root", "f_nprim");
    double lumi = readParameter(base + "luminosity/luminosity.root", "lumi_nominal"); // ub^-1
    if (cutBbcVeto == 0) epsBbc = 1;    // no BBC veto in data and MC: nothing to correct
    if (!cutRequireNPrim2) fNprim = 1;  // no N_prim cut in data and MC: nothing to correct

    // Everything that divides the corrected yield, in ub^-1; 1000 ub = 1 mb.
    double denominator = epsPid * epsVz * epsBbc * fNprim * lumi * branchingRatio;
    double toMb = 1.0 / denominator / 1000.0;

    // ---------------------------------------------------------------------------------
    // Inputs: the two yields, the bin-by-bin efficiency, the unfolded yields
    // ---------------------------------------------------------------------------------
    const char *yieldName[2] = {"sideband", "binfit"};          // index y
    const char *correctionName[2] = {"binbybin", "unfolding"};  // index c
    TFile *yield2dFile = TFile::Open(base + "yield_2d/yield_2d.root");
    TFile *yield1dFile = TFile::Open(base + "yield_1d/yield_1d.root");
    TFile *effFile = TFile::Open(base + "mc_efficiency/mc_efficiency.root");
    TFile *unfoldFile = TFile::Open(base + "unfolding/unfolding.root");
    TH1D *effPt = (TH1D *)effFile->Get("eff_pt");
    TH1D *effY = (TH1D *)effFile->Get("eff_y");
    TH1D *yieldPt[2] = {(TH1D *)yield2dFile->Get("proj_pt_sub"), (TH1D *)yield1dFile->Get("yield_pt_fit")};
    TH1D *yieldY[2] = {(TH1D *)yield2dFile->Get("proj_y_sub"), (TH1D *)yield1dFile->Get("yield_y_fit")};
    // For the sideband yield: W_out of every bin and the bootstrap uncertainty of R (step 5).
    // W_out sigma_R is inside the error of every bin and is common to all bins.
    TH1D *wOutPt = (TH1D *)yield2dFile->Get("proj_pt_wout");
    TH1D *wOutY = (TH1D *)yield2dFile->Get("proj_y_wout");
    double sigmaR = ((TParameter<double> *)yield2dFile->Get("R_sigma"))->GetVal();

    // ---------------------------------------------------------------------------------
    // N_corrected for the four methods: [yield][correction]
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *correctedPt[2][2], *correctedY[2][2];
    for (int y = 0; y < 2; y++)
    {
        // ----- bin by bin: S / (rc/mc); error from the data and from the MC statistics -----
        TString tag = Form("_%s_%s", yieldName[y], correctionName[0]);
        correctedPt[y][0] = new TH1D("corrected_pt" + tag, ";pair p_{T} [GeV/c];#phi #rightarrow K^{+}K^{-} per bin", nPtBins, ptEdges);
        correctedY[y][0] = new TH1D("corrected_y" + tag, ";pair y;#phi #rightarrow K^{+}K^{-} per bin", nYBins, yEdges);
        for (int bin = 1; bin <= nPtBins; bin++)
        {
            double signal = yieldPt[y]->GetBinContent(bin), signalError = yieldPt[y]->GetBinError(bin);
            double eff = effPt->GetBinContent(bin), effError = effPt->GetBinError(bin);
            double corrected = signal / eff;
            double errorFromData = signalError / eff;
            double errorFromMC = corrected * effError / eff;
            correctedPt[y][0]->SetBinContent(bin, corrected);
            correctedPt[y][0]->SetBinError(bin, std::sqrt(errorFromData * errorFromData + errorFromMC * errorFromMC));
        }
        for (int bin = 1; bin <= nYBins; bin++)
        {
            double signal = yieldY[y]->GetBinContent(bin), signalError = yieldY[y]->GetBinError(bin);
            double eff = effY->GetBinContent(bin), effError = effY->GetBinError(bin);
            double corrected = signal / eff;
            double errorFromData = signalError / eff;
            double errorFromMC = corrected * effError / eff;
            correctedY[y][0]->SetBinContent(bin, corrected);
            correctedY[y][0]->SetBinError(bin, std::sqrt(errorFromData * errorFromData + errorFromMC * errorFromMC));
        }

        // ----- unfolding: the unfolded yields of step 17 -----
        tag = Form("_%s_%s", yieldName[y], correctionName[1]);
        correctedPt[y][1] = (TH1D *)unfoldFile->Get(Form("corrected_pt_%s", yieldName[y]))->Clone("corrected_pt" + tag);
        correctedY[y][1] = (TH1D *)unfoldFile->Get(Form("corrected_y_%s", yieldName[y]))->Clone("corrected_y" + tag);
        correctedPt[y][1]->SetDirectory(0);
        correctedY[y][1]->SetDirectory(0);
    }

    // ---------------------------------------------------------------------------------
    // Cross sections for the four methods
    // ---------------------------------------------------------------------------------
    // pT^2 edges of the pT bins
    double pt2Edges[nPtBins + 1];
    for (int k = 0; k <= nPtBins; k++) pt2Edges[k] = ptEdges[k] * ptEdges[k];

    TH1D *dSigmaDPt[2][2], *dSigmaDY[2][2], *dSigmaDPt2[2][2];
    double totalFromPt[2][2], totalFromPtError[2][2], totalFromY[2][2], totalFromYError[2][2]; // mb
    for (int y = 0; y < 2; y++)
    {
        for (int c = 0; c < 2; c++)
        {
            TString tag = Form("_%s_%s", yieldName[y], correctionName[c]);
            dSigmaDPt[y][c] = new TH1D("dsigma_dpt" + tag, ";pair p_{T} [GeV/c];d#sigma/dp_{T} [mb/(GeV/c)]", nPtBins, ptEdges);
            dSigmaDY[y][c] = new TH1D("dsigma_dy" + tag, ";pair y;d#sigma/dy [mb]", nYBins, yEdges);
            dSigmaDPt2[y][c] = new TH1D("dsigma_dpt2" + tag, ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]", nPtBins, pt2Edges);

            // pair pT: cross section of the bin [mb], then per unit pT and per unit pT^2
            double total = 0, totalError2 = 0;
            for (int bin = 1; bin <= nPtBins; bin++)
            {
                double sigma = correctedPt[y][c]->GetBinContent(bin) * toMb;
                double sigmaError = correctedPt[y][c]->GetBinError(bin) * toMb;
                double widthPt = ptEdges[bin] - ptEdges[bin - 1];
                double widthPt2 = pt2Edges[bin] - pt2Edges[bin - 1];
                dSigmaDPt[y][c]->SetBinContent(bin, sigma / widthPt);
                dSigmaDPt[y][c]->SetBinError(bin, sigmaError / widthPt);
                dSigmaDPt2[y][c]->SetBinContent(bin, sigma / widthPt2);
                dSigmaDPt2[y][c]->SetBinError(bin, sigmaError / widthPt2);
                total += sigma;
                totalError2 += sigmaError * sigmaError;
            }
            // Sum of the bins: the bins are taken as independent, except for the part of the error that
            // comes from R, which is the same R in every bin and so adds linearly. Done for the sideband
            // yield with both corrections. For the unfolded result the R part of a bin is taken as for
            // the bin-by-bin one, W_out sigma_R / (rc/mc); the correlations between unfolded bins from
            // the migration are not used (they nearly cancel in the sum).
            if (y == 0)
            {
                double sumFromR = 0, sumFromR2 = 0;
                for (int bin = 1; bin <= nPtBins; bin++)
                {
                    double fromR = wOutPt->GetBinContent(bin) * sigmaR / effPt->GetBinContent(bin) * toMb; // mb
                    sumFromR += fromR;
                    sumFromR2 += fromR * fromR;
                }
                totalError2 += sumFromR * sumFromR - sumFromR2;
            }
            totalFromPt[y][c] = total;
            totalFromPtError[y][c] = std::sqrt(totalError2);

            // pair rapidity
            total = 0;
            totalError2 = 0;
            for (int bin = 1; bin <= nYBins; bin++)
            {
                double sigma = correctedY[y][c]->GetBinContent(bin) * toMb;
                double sigmaError = correctedY[y][c]->GetBinError(bin) * toMb;
                double widthY = yEdges[bin] - yEdges[bin - 1];
                dSigmaDY[y][c]->SetBinContent(bin, sigma / widthY);
                dSigmaDY[y][c]->SetBinError(bin, sigmaError / widthY);
                total += sigma;
                totalError2 += sigmaError * sigmaError;
            }
            if (y == 0) // the common R part, as for pT
            {
                double sumFromR = 0, sumFromR2 = 0;
                for (int bin = 1; bin <= nYBins; bin++)
                {
                    double fromR = wOutY->GetBinContent(bin) * sigmaR / effY->GetBinContent(bin) * toMb; // mb
                    sumFromR += fromR;
                    sumFromR2 += fromR * fromR;
                }
                totalError2 += sumFromR * sumFromR - sumFromR2;
            }
            totalFromY[y][c] = total;
            totalFromYError[y][c] = std::sqrt(totalError2);
        }
    }

    // ---------------------------------------------------------------------------------
    // Cross-check: 2-D bin by bin. The yield of every (y, pT) cell (step 5) is divided by the
    // efficiency of that cell, rc/mc in (pT, y), and the corrected cells are added over y (for a
    // pT bin) or over pT (for a y bin). Unlike the 1-D bin by bin, a pT bin does not rely on the
    // rapidity distribution of the MC inside it, and a y bin does not rely on its pT distribution.
    // Sideband yield only (the 1-D bin fits have no cells). It is never THE result.
    // Errors: the cell errors in quadrature (data and MC statistics).
    // ---------------------------------------------------------------------------------
    TH2D *yieldCells = (TH2D *)yield2dFile->Get("yield_2d_sub"); // x = pair y, y = pair pT
    TH2D *effCells = (TH2D *)effFile->Get("eff_pt_y");            // x = pair pT, y = pair y
    TH1D *corrected2dPt = new TH1D("corrected_pt_sideband_binbybin2d", ";pair p_{T} [GeV/c];#phi #rightarrow K^{+}K^{-} per bin", nPtBins, ptEdges);
    TH1D *corrected2dY = new TH1D("corrected_y_sideband_binbybin2d", ";pair y;#phi #rightarrow K^{+}K^{-} per bin", nYBins, yEdges);
    double variance2dPt[nPtBins + 1], variance2dY[nYBins + 1];
    for (int k = 0; k <= nPtBins; k++) variance2dPt[k] = 0;
    for (int k = 0; k <= nYBins; k++) variance2dY[k] = 0;
    int nCellsSkipped = 0;
    for (int ptBin = 1; ptBin <= nPtBins; ptBin++)
    {
        for (int yBin = 1; yBin <= nYBins; yBin++)
        {
            double signal = yieldCells->GetBinContent(yBin, ptBin), signalError = yieldCells->GetBinError(yBin, ptBin);
            double eff = effCells->GetBinContent(ptBin, yBin), effError = effCells->GetBinError(ptBin, yBin);
            if (eff <= 0)
            {
                nCellsSkipped++;
                continue;
            }
            double corrected = signal / eff;
            double variance = std::pow(signalError / eff, 2) + std::pow(corrected * effError / eff, 2);
            corrected2dPt->AddBinContent(ptBin, corrected);
            corrected2dY->AddBinContent(yBin, corrected);
            variance2dPt[ptBin] += variance;
            variance2dY[yBin] += variance;
        }
    }
    TH1D *dSigma2dDPt = new TH1D("dsigma_dpt_sideband_binbybin2d", ";pair p_{T} [GeV/c];d#sigma/dp_{T} [mb/(GeV/c)]", nPtBins, ptEdges);
    TH1D *dSigma2dDPt2 = new TH1D("dsigma_dpt2_sideband_binbybin2d", ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]", nPtBins, pt2Edges);
    TH1D *dSigma2dDY = new TH1D("dsigma_dy_sideband_binbybin2d", ";pair y;d#sigma/dy [mb]", nYBins, yEdges);
    double total2dFromPt = 0, total2dFromPtError = 0, total2dFromY = 0, total2dFromYError = 0;
    for (int bin = 1; bin <= nPtBins; bin++)
    {
        corrected2dPt->SetBinError(bin, std::sqrt(variance2dPt[bin]));
        double sigma = corrected2dPt->GetBinContent(bin) * toMb, sigmaError = corrected2dPt->GetBinError(bin) * toMb;
        dSigma2dDPt->SetBinContent(bin, sigma / (ptEdges[bin] - ptEdges[bin - 1]));
        dSigma2dDPt->SetBinError(bin, sigmaError / (ptEdges[bin] - ptEdges[bin - 1]));
        dSigma2dDPt2->SetBinContent(bin, sigma / (pt2Edges[bin] - pt2Edges[bin - 1]));
        dSigma2dDPt2->SetBinError(bin, sigmaError / (pt2Edges[bin] - pt2Edges[bin - 1]));
        total2dFromPt += sigma;
        total2dFromPtError += sigmaError * sigmaError;
    }
    for (int bin = 1; bin <= nYBins; bin++)
    {
        corrected2dY->SetBinError(bin, std::sqrt(variance2dY[bin]));
        double sigma = corrected2dY->GetBinContent(bin) * toMb, sigmaError = corrected2dY->GetBinError(bin) * toMb;
        dSigma2dDY->SetBinContent(bin, sigma / (yEdges[bin] - yEdges[bin - 1]));
        dSigma2dDY->SetBinError(bin, sigmaError / (yEdges[bin] - yEdges[bin - 1]));
        total2dFromY += sigma;
        total2dFromYError += sigmaError * sigmaError;
    }
    total2dFromPtError = std::sqrt(total2dFromPtError);
    total2dFromYError = std::sqrt(total2dFromYError);

    // ---------------------------------------------------------------------------------
    // Print and write the numbers
    // ---------------------------------------------------------------------------------
    FILE *summary = fopen(outDir + "cross_section.txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Cross sections, %s phi -> K+K-, variation %s. Statistical errors only.\n", sampleName, variation.Data());
        fprintf(out, "eps_PID  = %.4f\n", epsPid);
        fprintf(out, "eps_Vz   = %.4f\n", epsVz);
        fprintf(out, "eps_BBC  = %.4f   (BBC veto: %s)\n", epsBbc, bbcVetoName());
        fprintf(out, "f_Nprim  = %.4f%s\n", fNprim, cutRequireNPrim2 ? "" : "   (N_prim cut off)");
        fprintf(out, "L        = %.4f ub^-1\n", lumi);
        fprintf(out, "BR       = %.4f\n", branchingRatio);
        fprintf(out, "product  = %.4f ub^-1\n", denominator);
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
                fprintf(out, "sum of the pT bins: sigma(|y| < %g, pT <= %g GeV/c) = %.4f +- %.4f mb\n", cutPairYMax, cutPairPtMax, totalFromPt[y][c],
                        totalFromPtError[y][c]);
                fprintf(out, "y                 S                 N_corrected          dsigma/dy [mb]\n");
                for (int bin = 1; bin <= nYBins; bin++)
                    fprintf(out, "%5.2f to %5.2f    %6.2f +- %5.2f   %8.1f +- %6.1f     %9.4f +- %7.4f\n", yEdges[bin - 1], yEdges[bin],
                            yieldY[y]->GetBinContent(bin), yieldY[y]->GetBinError(bin), correctedY[y][c]->GetBinContent(bin),
                            correctedY[y][c]->GetBinError(bin), dSigmaDY[y][c]->GetBinContent(bin), dSigmaDY[y][c]->GetBinError(bin));
                fprintf(out, "sum of the y bins:  sigma(|y| < %g, pT <= %g GeV/c) = %.4f +- %.4f mb\n", cutPairYMax, cutPairPtMax, totalFromY[y][c],
                        totalFromYError[y][c]);
            }
        }
    }
    for (FILE *out : streams)
    {
        fprintf(out, "\n# cross-check: yield sideband, correction 2-D bin by bin (cells S / [rc/mc](pT, y), then projected)%s\n", nCellsSkipped > 0 ? Form("; %d cells without efficiency skipped", nCellsSkipped) : "");
        fprintf(out, "pT [GeV/c]        N_corrected          dsigma/dpT [mb/(GeV/c)]   ratio to the 1-D bin by bin\n");
        for (int bin = 1; bin <= nPtBins; bin++)
            fprintf(out, "%.3f - %.3f   %8.1f +- %6.1f     %9.4f +- %7.4f       %.3f\n", ptEdges[bin - 1], ptEdges[bin], corrected2dPt->GetBinContent(bin), corrected2dPt->GetBinError(bin),
                    dSigma2dDPt->GetBinContent(bin), dSigma2dDPt->GetBinError(bin), dSigma2dDPt->GetBinContent(bin) / dSigmaDPt[0][0]->GetBinContent(bin));
        fprintf(out, "sum of the pT bins: %.4f +- %.4f mb\n", total2dFromPt, total2dFromPtError);
        fprintf(out, "y                 N_corrected          dsigma/dy [mb]            ratio to the 1-D bin by bin\n");
        for (int bin = 1; bin <= nYBins; bin++)
            fprintf(out, "%5.2f to %5.2f    %8.1f +- %6.1f     %9.4f +- %7.4f       %.3f\n", yEdges[bin - 1], yEdges[bin], corrected2dY->GetBinContent(bin), corrected2dY->GetBinError(bin),
                    dSigma2dDY->GetBinContent(bin), dSigma2dDY->GetBinError(bin), dSigma2dDY->GetBinContent(bin) / dSigmaDY[0][0]->GetBinContent(bin));
        fprintf(out, "sum of the y bins:  %.4f +- %.4f mb\n", total2dFromY, total2dFromYError);
    }
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Save: the result without a suffix, then the four methods and the inputs
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "cross_section.root", "RECREATE");
    dSigmaDY[yieldMethod][correctionMethod]->Clone("dsigma_dy")->Write();
    dSigmaDPt[yieldMethod][correctionMethod]->Clone("dsigma_dpt")->Write();
    dSigmaDPt2[yieldMethod][correctionMethod]->Clone("dsigma_dpt2")->Write();
    for (int y = 0; y < 2; y++)
    {
        for (int c = 0; c < 2; c++)
        {
            dSigmaDY[y][c]->Write();
            dSigmaDPt[y][c]->Write();
            dSigmaDPt2[y][c]->Write();
            correctedPt[y][c]->Write();
            correctedY[y][c]->Write();
        }
        yieldPt[y]->Write(Form("yield_pt_%s", yieldName[y]));
        yieldY[y]->Write(Form("yield_y_%s", yieldName[y]));
    }
    effPt->Write("eff_pt");
    effY->Write("eff_y");
    // the 2-D bin-by-bin cross-check
    corrected2dPt->Write();
    corrected2dY->Write();
    dSigma2dDPt->Write();
    dSigma2dDPt2->Write();
    dSigma2dDY->Write();
    TParameter<double>("sigma_from_pt_sideband_binbybin2d", total2dFromPt).Write();
    TParameter<double>("sigma_from_pt_sideband_binbybin2d_err", total2dFromPtError).Write();
    TParameter<double>("sigma_from_y_sideband_binbybin2d", total2dFromY).Write();
    TParameter<double>("sigma_from_y_sideband_binbybin2d_err", total2dFromYError).Write();
    TParameter<double>("eps_pid", epsPid).Write();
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
            TParameter<double>(Form("sigma_from_y_%s_%s", yieldName[y], correctionName[c]), totalFromY[y][c]).Write();
            TParameter<double>(Form("sigma_from_y_%s_%s_err", yieldName[y], correctionName[c]), totalFromYError[y][c]).Write();
        }
    TParameter<int>("yield_method", yieldMethod).Write();
    TParameter<int>("correction_method", correctionMethod).Write();
    outFile->Close();

    // ---------------------------------------------------------------------------------
    // Plot: the three cross sections. The result is filled; the other three methods are open.
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1800, 600);
    canvas->Divide(3, 1);
    TH1D *(*list[3])[2] = {dSigmaDY, dSigmaDPt, dSigmaDPt2};
    const char *range[3] = {Form("p_{T} #leq %g GeV/c", cutPairPtMax), Form("|y| < %g", cutPairYMax), Form("|y| < %g", cutPairYMax)};
    const char *methodLabel[2][2] = {{"2-D sideband yield, bin by bin", "2-D sideband yield, unfolding"}, {"1-D bin fits, bin by bin", "1-D bin fits, unfolding"}};
    int openMarker[2][2] = {{24, 25}, {26, 32}};
    int otherColor[2][2] = {{kGray + 2, kGreen + 2}, {kOrange + 7, kMagenta + 1}};
    for (int pad = 0; pad < 3; pad++)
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
        result->SetMarkerColor(kBlue + 1);
        result->SetLineColor(kBlue + 1);
        result->SetLineWidth(2);
        result->SetMinimum(0);
        result->SetMaximum(2.3 * result->GetMaximum());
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
        text.DrawLatex(0.19, 0.88, "Coherent #phi #rightarrow K^{+}K^{-}, Au+Au 200 GeV, zdcmb");
        text.DrawLatex(0.19, 0.83, Form("%s, variation: %s", range[pad], variation.Data()));
        text.DrawLatex(0.19, 0.78, "statistical errors only");
    }
    canvas->Print(outDir + "cross_section.pdf");
    canvas->Print(outDir + "cross_section.png");
}
