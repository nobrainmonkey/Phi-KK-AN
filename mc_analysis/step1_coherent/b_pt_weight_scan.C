// Run from mc_analysis/step1_coherent/, after b_rho_fit.C:
//     root -l -b -q b_pt_weight_scan.C          10 data bins of 10 MeV/c  -> b_pt_weight_scan.pdf/.png/.root
//     root -l -b -q 'b_pt_weight_scan.C(0)'     the 4 analysis bins       -> b_pt_weight_scan_analysis_bins.pdf/.png/.root
//     root -l -b -q 'b_pt_weight_scan.C(5)'     any other number of equal bins between 0 and 0.1 GeV/c
//
// Finds the slope b of the generated coherent pT shape
//     dN/dpT ~ pT * exp(-b * pT^2) * [1 - c * exp(-pT^2 / (2 s^2))]
// for which the reconstructed coherent phi MC matches the data pT distribution best.
// c and s (the suppression at very low pT, from the interference of the two nuclei) are fixed
// to the values measured with coherent rho in the same data: rho_c, rho_s in b_rho_fit.root.
// Only b is scanned; the b of the rho itself (rho_b) is marked for comparison.
//
// MC: generated flat in pT, so a pair gets the weight
//         w * mcPt * exp(-b * mcPt^2) * [1 - c * exp(-mcPt^2 / (2 s^2))]
//     with mcPt the GENERATED pair pT. For every b on a grid, the selected MC pairs are counted in
//     bins of RECONSTRUCTED pT ("rc"). ../efficiencies/minitree/minitree.root, the data cuts (as
//     read_minitree.C). No rapidity weight is applied (the generated rapidity is flat).
//
// Data: ../../data_analysis/intime_coherent.root, tree uls, pileup weight w. In every pT bin the
//     background is subtracted as in data_analysis/mass_fit_yield/yield_2d.C:
//         S = W_win - R * W_out
//     W_win = sum of w in the mass window, W_out = sum of w outside it, R = B_win / B_out from the
//     fit of all pairs (R_exppower in yield_2d_coherent.root).
//
// chi2(b) = sum over bins of (S - N * rc)^2 / variance
//     N        scales the MC to the total data signal
//     variance the expected fluctuation of S in the bin, not the observed one, so that bins with
//              few or no pairs are handled correctly:
//                  k * (N * rc + R * W_out) + R^2 * sum(w^2 outside the window)
//              k = sum(w^2) / sum(w) of the data pairs in the mass window
//     ndf      = bins - 2 (N and b)
// The MC statistical error is negligible (155k selected pairs).
//
// Three references are compared with the data in the same way, each with ndf = bins - 1:
//     the MC without any pT weight (flat generated pT),
//     the MC weighted with the measured rho pT histogram (rho_pt_y05_tof in b_rho_fit.root), and
//     the MC weighted with the STARlight coherent phi pT histogram (PtKa in ../../mc/starlight.root;
//     Au+Au, XnXn, narrow resonance, interference on, 100k generated phi in |y| < 0.5).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TLine.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>

void b_pt_weight_scan(int nUniformBins = 10)
{
    // ---------------------------------------------------------------------------------
    // Cuts (the data selection, as read_minitree.C)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04; // GeV/c^2
    const double pairPtMax = 0.1;                 // GeV/c, coherent

    // ---------------------------------------------------------------------------------
    // Bins of reconstructed pT for the comparison
    //   nUniformBins = 0: the 4 analysis bins;  otherwise: that many equal bins from 0 to 0.1
    // ---------------------------------------------------------------------------------
    const int maxPtBins = 50;
    int nPtBins = 0;
    double ptEdges[maxPtBins + 1];
    if (nUniformBins == 0)
    {
        nPtBins = 4;
        ptEdges[0] = 0;
        ptEdges[1] = 0.03;
        ptEdges[2] = 0.05;
        ptEdges[3] = 0.065;
        ptEdges[4] = 0.10;
    }
    else
    {
        nPtBins = nUniformBins;
        if (nPtBins > maxPtBins) nPtBins = maxPtBins;
        for (int e = 0; e <= nPtBins; e++) ptEdges[e] = pairPtMax * e / nPtBins;
    }
    const char *tag = nUniformBins == 0 ? "_analysis_bins" : (nUniformBins == 10 ? "" : Form("_%dbins", nUniformBins));

    // ---------------------------------------------------------------------------------
    // Grid of b values: 0, 10, 20, ... 1000 (GeV/c)^-2
    // ---------------------------------------------------------------------------------
    const int nB = 101;
    const double bStep = 10;
    double bValue[nB];
    for (int kB = 0; kB < nB; kB++) bValue[kB] = kB * bStep;

    // ---------------------------------------------------------------------------------
    // Data: sums of w per pT bin, inside and outside the mass window
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *dataWin = new TH1D("data_w_window", ";pair p_{T} [GeV/c];sum of w", nPtBins, ptEdges);
    TH1D *dataOut = new TH1D("data_w_outside", ";pair p_{T} [GeV/c];sum of w", nPtBins, ptEdges);
    dataWin->Sumw2();
    dataOut->Sumw2();

    TFile *dataSkim = TFile::Open("../../data_analysis/intime_coherent.root");
    TTree *dataTree = (TTree *)dataSkim->Get("uls");
    Double_t dataPairPt, dataW;
    Int_t dataInWindow;
    dataTree->SetBranchAddress("pair_pt", &dataPairPt);
    dataTree->SetBranchAddress("w", &dataW);
    dataTree->SetBranchAddress("in_window", &dataInWindow);
    for (Long64_t i = 0; i < dataTree->GetEntries(); i++)
    {
        dataTree->GetEntry(i);
        if (dataInWindow == 1) dataWin->Fill(dataPairPt, dataW);
        else dataOut->Fill(dataPairPt, dataW);
    }

    // R = B_win / B_out from the fit of all pairs.
    TFile *yieldFile = TFile::Open("../../data_analysis/mass_fit_yield/output_2d/coherent/yield_2d_coherent.root");
    TParameter<double> *rParameter = (TParameter<double> *)yieldFile->Get("R_exppower");
    double R = rParameter->GetVal();

    // Signal per bin, S = W_win - R W_out, and k = sum(w^2) / sum(w) of the window pairs.
    gROOT->cd();
    TH1D *dataPt = new TH1D("data_pt", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    double sumWWin = 0, sumW2Win = 0, totalSignal = 0;
    for (int bin = 1; bin <= nPtBins; bin++)
    {
        double wWin = dataWin->GetBinContent(bin), w2Win = dataWin->GetBinError(bin) * dataWin->GetBinError(bin);
        double wOut = dataOut->GetBinContent(bin), w2Out = dataOut->GetBinError(bin) * dataOut->GetBinError(bin);
        dataPt->SetBinContent(bin, wWin - R * wOut);
        dataPt->SetBinError(bin, std::sqrt(w2Win + R * R * w2Out)); // observed error, for the plot
        sumWWin += wWin;
        sumW2Win += w2Win;
        totalSignal += wWin - R * wOut;
    }
    double k = sumW2Win / sumWWin;

    // ---------------------------------------------------------------------------------
    // Coherent rho, from b_rho_fit.C: shape parameters and the pT histogram
    // ---------------------------------------------------------------------------------
    TFile *rhoFile = TFile::Open("b_rho_fit.root");
    double rhoB = ((TParameter<double> *)rhoFile->Get("rho_b"))->GetVal(); // slope of the rho
    double rhoC = ((TParameter<double> *)rhoFile->Get("rho_c"))->GetVal(); // depth of the low-pT suppression
    double rhoS = ((TParameter<double> *)rhoFile->Get("rho_s"))->GetVal(); // its width [GeV/c]
    gROOT->cd();
    TH1D *rhoHist = (TH1D *)rhoFile->Get("rho_pt_y05_tof")->Clone("rho_pt_histogram");

    // ---------------------------------------------------------------------------------
    // STARlight coherent phi: generated pair pT histogram, 0 to 0.15 GeV/c
    // ---------------------------------------------------------------------------------
    TFile *starlightFile = TFile::Open("../../mc/starlight.root");
    gROOT->cd();
    TH1F *starlightHist = (TH1F *)starlightFile->Get("PtKa")->Clone("starlight_pt_histogram");

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../efficiencies/minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");

    Int_t sample;                                   // 0 coherent, 1 incoherent
    Float_t w;                                      // event weight
    Float_t mcPt;                                   // generated pair pT
    Int_t bbcEast, bbcWest;                         // BBC veto bits
    Int_t nPrimVertices, nStoredVertices, nPrimSum; // event multiplicity
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;         // reconstructed pair and its vertex
    Int_t kpNHitsFit, kmNHitsFit;                   // reconstructed kaons
    Float_t kpVx, kpVy, kpVz;                       // reconstructed vertex [cm]
    Float_t rcMass, rcPt, rcY;                      // reconstructed pair

    tree->SetBranchStatus("*", 0); // everything off, then on what is used
    tree->SetBranchStatus("sample", 1);
    tree->SetBranchStatus("w", 1);
    tree->SetBranchStatus("mc_pt", 1);
    tree->SetBranchStatus("bbc_east", 1);
    tree->SetBranchStatus("bbc_west", 1);
    tree->SetBranchStatus("n_prim_vertices", 1);
    tree->SetBranchStatus("n_stored_vertices", 1);
    tree->SetBranchStatus("n_prim_sum", 1);
    tree->SetBranchStatus("rc_both", 1);
    tree->SetBranchStatus("rc_same_vertex", 1);
    tree->SetBranchStatus("rc_kp_vtx_nprim", 1);
    tree->SetBranchStatus("rc_kp_nhits_fit", 1);
    tree->SetBranchStatus("rc_km_nhits_fit", 1);
    tree->SetBranchStatus("rc_kp_vx", 1);
    tree->SetBranchStatus("rc_kp_vy", 1);
    tree->SetBranchStatus("rc_kp_vz", 1);
    tree->SetBranchStatus("rc_mass", 1);
    tree->SetBranchStatus("rc_pt", 1);
    tree->SetBranchStatus("rc_y", 1);

    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);
    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &kpVtxNPrim);
    tree->SetBranchAddress("rc_kp_nhits_fit", &kpNHitsFit);
    tree->SetBranchAddress("rc_km_nhits_fit", &kmNHitsFit);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);

    // ---------------------------------------------------------------------------------
    // Sums of weights of the selected pairs per reconstructed pT bin
    //   rcSum[kB][bin]  with the pT shape of b = bValue[kB]
    //   rcFlat[bin]     without pT weight (the MC as generated, flat in pT)
    //   rcRhoHist[bin]  with the measured rho pT histogram as the generated shape
    //   rcStarlight[bin] with the STARlight phi pT histogram as the generated shape
    // ---------------------------------------------------------------------------------
    double rcSum[nB][maxPtBins];
    double rcFlat[maxPtBins];
    double rcRhoHist[maxPtBins];
    double rcStarlight[maxPtBins];
    for (int bin = 0; bin < nPtBins; bin++)
    {
        rcFlat[bin] = 0;
        rcRhoHist[bin] = 0;
        rcStarlight[bin] = 0;
        for (int kB = 0; kB < nB; kB++) rcSum[kB][bin] = 0;
    }

    // ---------------------------------------------------------------------------------
    // Loop over the generated phi
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != 0) continue; // coherent sample only

        // The data cuts.
        bool passBoth = rcBoth == 1;
        bool passSameVertex = rcSameVertex == 1;
        bool passVertexMult = kpVtxNPrim == 2;
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;
        bool passBbc = bbcEast == 0 && bbcWest == 0;
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;
        bool passVz = std::abs(kpVz - vzCentre) <= vzHalfWidth;
        bool passVr = std::hypot(kpVx, kpVy) <= vrMax;
        bool passY = std::abs(rcY) < pairYMax;
        bool passMass = rcMass > massLow && rcMass < massHigh;
        bool passPt = rcPt <= pairPtMax;

        if (!passBoth) continue;
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        // Reconstructed pT bin of the pair: 0 .. nPtBins - 1
        int bin = dataPt->FindBin(rcPt) - 1;
        if (bin < 0 || bin >= nPtBins) continue;

        rcFlat[bin] += w;

        double rhoHistWeight = rhoHist->Interpolate(mcPt); // rho dN/dpT at the generated pT
        if (rhoHistWeight < 0) rhoHistWeight = 0;          // a bin can be negative after the like-sign subtraction
        rcRhoHist[bin] += w * rhoHistWeight;

        double starlightWeight = starlightHist->Interpolate(mcPt); // STARlight dN/dpT at the generated pT
        rcStarlight[bin] += w * starlightWeight;

        // Generated shape pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))] for every b.
        double suppression = 1 - rhoC * std::exp(-mcPt * mcPt / (2 * rhoS * rhoS)); // low-pT suppression, does not depend on b
        for (int kB = 0; kB < nB; kB++)
        {
            double ptWeight = mcPt * std::exp(-bValue[kB] * mcPt * mcPt) * suppression;
            rcSum[kB][bin] += w * ptWeight;
        }
    }

    // ---------------------------------------------------------------------------------
    // chi2 of every b: data signal against N * rc, N scales the MC to the total data signal
    // ---------------------------------------------------------------------------------
    double chi2[nB], norm[nB];
    for (int kB = 0; kB < nB; kB++)
    {
        double totalMC = 0;
        for (int bin = 0; bin < nPtBins; bin++) totalMC += rcSum[kB][bin];
        norm[kB] = totalSignal / totalMC;

        chi2[kB] = 0;
        for (int bin = 0; bin < nPtBins; bin++)
        {
            double signal = dataPt->GetBinContent(bin + 1);
            double expected = norm[kB] * rcSum[kB][bin];
            double wOut = dataOut->GetBinContent(bin + 1);
            double w2Out = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
            double variance = k * (expected + R * wOut) + R * R * w2Out; // expected fluctuation of S
            chi2[kB] += (signal - expected) * (signal - expected) / variance;
        }
    }

    // The same for the MC without pT weight.
    double totalFlat = 0;
    for (int bin = 0; bin < nPtBins; bin++) totalFlat += rcFlat[bin];
    double normFlat = totalSignal / totalFlat;
    double chi2Flat = 0;
    for (int bin = 0; bin < nPtBins; bin++)
    {
        double signal = dataPt->GetBinContent(bin + 1);
        double expected = normFlat * rcFlat[bin];
        double wOut = dataOut->GetBinContent(bin + 1);
        double w2Out = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2Flat += (signal - expected) * (signal - expected) / variance;
    }

    // The same for the MC with the rho pT histogram.
    double totalRhoHist = 0;
    for (int bin = 0; bin < nPtBins; bin++) totalRhoHist += rcRhoHist[bin];
    double normRhoHist = totalSignal / totalRhoHist;
    double chi2RhoHist = 0;
    for (int bin = 0; bin < nPtBins; bin++)
    {
        double signal = dataPt->GetBinContent(bin + 1);
        double expected = normRhoHist * rcRhoHist[bin];
        double wOut = dataOut->GetBinContent(bin + 1);
        double w2Out = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2RhoHist += (signal - expected) * (signal - expected) / variance;
    }

    // The same for the MC with the STARlight pT histogram.
    double totalStarlight = 0;
    for (int bin = 0; bin < nPtBins; bin++) totalStarlight += rcStarlight[bin];
    double normStarlight = totalSignal / totalStarlight;
    double chi2Starlight = 0;
    for (int bin = 0; bin < nPtBins; bin++)
    {
        double signal = dataPt->GetBinContent(bin + 1);
        double expected = normStarlight * rcStarlight[bin];
        double wOut = dataOut->GetBinContent(bin + 1);
        double w2Out = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2Starlight += (signal - expected) * (signal - expected) / variance;
    }

    // ---------------------------------------------------------------------------------
    // Best b, and the range where chi2 is within 1 of the minimum (about 1 sigma)
    // ---------------------------------------------------------------------------------
    int best = 0;
    for (int kB = 0; kB < nB; kB++)
        if (chi2[kB] < chi2[best]) best = kB;

    // Refine with a parabola through the three grid points around the minimum.
    double bBest = bValue[best], chi2Best = chi2[best];
    if (best > 0 && best < nB - 1)
    {
        double yLeft = chi2[best - 1], yMid = chi2[best], yRight = chi2[best + 1];
        double curvature = yLeft - 2 * yMid + yRight;
        if (curvature > 0)
        {
            double shift = 0.5 * (yLeft - yRight) / curvature; // in grid steps
            bBest = bValue[best] + shift * bStep;
            chi2Best = yMid - 0.25 * (yLeft - yRight) * shift;
        }
    }

    // Where chi2 crosses minimum + 1, by linear interpolation between grid points.
    double bLow = -1, bHigh = -1; // -1: not reached inside the grid
    for (int kB = best; kB > 0; kB--)
    {
        if (chi2[kB - 1] < chi2Best + 1) continue;
        bLow = bValue[kB] - bStep * (chi2Best + 1 - chi2[kB]) / (chi2[kB - 1] - chi2[kB]);
        break;
    }
    for (int kB = best; kB < nB - 1; kB++)
    {
        if (chi2[kB + 1] < chi2Best + 1) continue;
        bHigh = bValue[kB] + bStep * (chi2Best + 1 - chi2[kB]) / (chi2[kB + 1] - chi2[kB]);
        break;
    }

    // Grid point closest to the b of the rho.
    int kRho = int(rhoB / bStep + 0.5);
    if (kRho < 0) kRho = 0;
    if (kRho > nB - 1) kRho = nB - 1;

    // ---------------------------------------------------------------------------------
    // Print
    // ---------------------------------------------------------------------------------
    const int ndf = nPtBins - 2;
    printf("\ncoherent phi: scan of b in dN/dpT ~ pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))], %d bins of reconstructed pT\n", nPtBins);
    printf("from the rho: c = %.3f, s = %.1f MeV/c (fixed), b = %.0f (for comparison)\n", rhoC, 1000 * rhoS, rhoB);
    printf("data: R = %.4f, k = %.3f, total signal = %.2f pairs\n", R, k, totalSignal);
    printf("%8s %8s    rc per bin, scaled to the data\n", "b", "chi2");
    for (int kB = 0; kB < nB; kB += 5)
    {
        printf("%8.0f %8.2f   ", bValue[kB], chi2[kB]);
        for (int bin = 0; bin < nPtBins; bin++) printf(" %5.2f", norm[kB] * rcSum[kB][bin]);
        printf("\n");
    }
    printf("%8s %8.2f   ", "no wgt", chi2Flat);
    for (int bin = 0; bin < nPtBins; bin++) printf(" %5.2f", normFlat * rcFlat[bin]);
    printf("\n%8s %8.2f   ", "rho hist", chi2RhoHist);
    for (int bin = 0; bin < nPtBins; bin++) printf(" %5.2f", normRhoHist * rcRhoHist[bin]);
    printf("\n%8s %8.2f   ", "starlight", chi2Starlight);
    for (int bin = 0; bin < nPtBins; bin++) printf(" %5.2f", normStarlight * rcStarlight[bin]);
    printf("\n%8s %8s   ", "data S", "");
    for (int bin = 0; bin < nPtBins; bin++) printf(" %5.2f", dataPt->GetBinContent(bin + 1));
    printf("\n%8s %8s   ", "+-", "");
    for (int bin = 0; bin < nPtBins; bin++) printf(" %5.2f", dataPt->GetBinError(bin + 1));
    printf("\n\n");
    printf("best b = %.0f (GeV/c)^-2, chi2/ndf = %.2f/%d, p = %.2f\n", bBest, chi2Best, ndf, TMath::Prob(chi2Best, ndf));
    if (bLow >= 0) printf("chi2 < minimum + 1 from b = %.0f", bLow);
    else printf("chi2 < minimum + 1 from below b = %.0f", bValue[0]);
    if (bHigh >= 0) printf(" to %.0f\n", bHigh);
    else printf(" to above %.0f\n", bValue[nB - 1]);
    printf("at the rho value b = %.0f (grid point %.0f): chi2/ndf = %.2f/%d, p = %.2f\n", rhoB, bValue[kRho], chi2[kRho], nPtBins - 1,
           TMath::Prob(chi2[kRho], nPtBins - 1));
    printf("references: no pT weight: chi2/ndf = %.2f/%d;  rho pT histogram: chi2/ndf = %.2f/%d\n", chi2Flat, nPtBins - 1, chi2RhoHist,
           nPtBins - 1);
    printf("            STARlight phi pT histogram: chi2/ndf = %.2f/%d, p = %.2f\n", chi2Starlight, nPtBins - 1,
           TMath::Prob(chi2Starlight, nPtBins - 1));

    // ---------------------------------------------------------------------------------
    // Plot: chi2 against b (left); data and reconstructed MC per pT bin (right)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 550);
    canvas->Divide(2, 1);

    canvas->cd(1);
    gPad->SetLeftMargin(0.12);
    TGraph *scan = new TGraph(nB, bValue, chi2);
    scan->SetName("chi2_vs_b");
    scan->SetTitle(Form("coherent #phi, %d p_{T} bins: #chi^{2} of rc against data;b [(GeV/c)^{-2}];#chi^{2}", nPtBins));
    scan->SetMarkerStyle(20);
    scan->SetMarkerSize(0.5);
    scan->Draw("ALP");
    TLine *oneSigma = new TLine(bValue[0], chi2Best + 1, bValue[nB - 1], chi2Best + 1);
    oneSigma->SetLineStyle(2);
    oneSigma->Draw();
    TLine *rhoLine = new TLine(rhoB, scan->GetHistogram()->GetMinimum(), rhoB, chi2Best + 6);
    rhoLine->SetLineColor(kBlue);
    rhoLine->SetLineStyle(2);
    rhoLine->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);
    text.DrawLatex(0.26, 0.85, "p_{T} e^{-b p_{T}^{2}} [1 - c e^{-p_{T}^{2}/2s^{2}}]");
    text.DrawLatex(0.26, 0.79, Form("c = %.3f, s = %.1f MeV/c from the #rho", rhoC, 1000 * rhoS));
    text.DrawLatex(0.26, 0.73, Form("best b = %.0f (GeV/c)^{-2}, #chi^{2}/ndf = %.2f/%d", bBest, chi2Best, ndf));
    if (bLow >= 0 && bHigh >= 0) text.DrawLatex(0.26, 0.67, Form("#chi^{2}_{min} + 1: %.0f to %.0f", bLow, bHigh));
    else if (bHigh >= 0) text.DrawLatex(0.26, 0.67, Form("#chi^{2}_{min} + 1: below %.0f", bHigh));
    else if (bLow >= 0) text.DrawLatex(0.26, 0.67, Form("#chi^{2}_{min} + 1: above %.0f", bLow));
    text.SetTextColor(kBlue);
    text.DrawLatex(0.26, 0.61, Form("dashed: b of the #rho = %.0f", rhoB));
    text.SetTextColor(kBlack);

    canvas->cd(2);
    gPad->SetLeftMargin(0.12);
    TH1D *mcBest = (TH1D *)dataPt->Clone("rc_pt_best_b");
    TH1D *mcRhoB = (TH1D *)dataPt->Clone("rc_pt_rho_b");
    TH1D *mcFlat = (TH1D *)dataPt->Clone("rc_pt_no_weight");
    TH1D *mcRhoHist = (TH1D *)dataPt->Clone("rc_pt_rho_histogram");
    TH1D *mcStarlight = (TH1D *)dataPt->Clone("rc_pt_starlight");
    for (int bin = 0; bin < nPtBins; bin++)
    {
        mcBest->SetBinContent(bin + 1, norm[best] * rcSum[best][bin]);
        mcBest->SetBinError(bin + 1, 0);
        mcRhoB->SetBinContent(bin + 1, norm[kRho] * rcSum[kRho][bin]);
        mcRhoB->SetBinError(bin + 1, 0);
        mcFlat->SetBinContent(bin + 1, normFlat * rcFlat[bin]);
        mcFlat->SetBinError(bin + 1, 0);
        mcRhoHist->SetBinContent(bin + 1, normRhoHist * rcRhoHist[bin]);
        mcRhoHist->SetBinError(bin + 1, 0);
        mcStarlight->SetBinContent(bin + 1, normStarlight * rcStarlight[bin]);
        mcStarlight->SetBinError(bin + 1, 0);
    }
    dataPt->SetTitle("coherent #phi: pairs per reconstructed p_{T} bin;pair p_{T} [GeV/c];pairs per bin");
    dataPt->SetMarkerStyle(20);
    dataPt->SetLineColor(kBlack);
    dataPt->SetMinimum(TMath::Min(0., 1.3 * dataPt->GetMinimum()));
    dataPt->SetMaximum(2.4 * dataPt->GetMaximum());
    dataPt->Draw("E");
    mcFlat->SetLineColor(kGray + 1);
    mcFlat->SetLineStyle(3);
    mcFlat->Draw("HIST SAME");
    mcRhoHist->SetLineColor(kGreen + 2);
    mcRhoHist->SetLineStyle(7);
    mcRhoHist->Draw("HIST SAME");
    mcStarlight->SetLineColor(kMagenta + 1);
    mcStarlight->SetLineWidth(2);
    mcStarlight->Draw("HIST SAME");
    mcRhoB->SetLineColor(kBlue);
    mcRhoB->SetLineStyle(2);
    mcRhoB->SetLineWidth(2);
    mcRhoB->Draw("HIST SAME");
    mcBest->SetLineColor(kRed);
    mcBest->SetLineWidth(2);
    mcBest->Draw("HIST SAME");
    dataPt->Draw("E SAME");
    TLegend *legend = new TLegend(0.33, 0.62, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(dataPt, "data, background subtracted", "lp");
    legend->AddEntry(mcBest, Form("rc, best b = %.0f: #chi^{2} = %.2f", bValue[best], chi2[best]), "l");
    legend->AddEntry(mcRhoB, Form("rc, b of the #rho = %.0f: #chi^{2} = %.2f", bValue[kRho], chi2[kRho]), "l");
    legend->AddEntry(mcRhoHist, Form("rc, #rho p_{T} histogram: #chi^{2} = %.2f", chi2RhoHist), "l");
    legend->AddEntry(mcStarlight, Form("rc, STARlight #phi p_{T}: #chi^{2} = %.2f", chi2Starlight), "l");
    legend->AddEntry(mcFlat, Form("rc, no p_{T} weight: #chi^{2} = %.2f", chi2Flat), "l");
    legend->Draw();

    canvas->Print(Form("b_pt_weight_scan%s.pdf", tag));
    canvas->Print(Form("b_pt_weight_scan%s.png", tag));

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("b_pt_weight_scan%s.root", tag), "RECREATE");
    scan->Write();
    dataPt->Write();
    dataWin->Write();
    dataOut->Write();
    mcBest->Write();
    mcRhoB->Write();
    mcFlat->Write();
    mcRhoHist->Write();
    mcStarlight->Write();
    rhoHist->Write();
    starlightHist->Write();
    out->Close();
}
