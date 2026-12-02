// Run from results/coherent/:
//     root -l -b -q 'step13_pt_shape_check.C("nominal")'        10 data bins of 10 MeV/c  -> pt_shape_check.root/.pdf/.png/.txt
//     root -l -b -q 'step13_pt_shape_check.C("nominal", 0)'     the analysis bins of cuts.h -> pt_shape_check_analysis_bins.*
//     root -l -b -q 'step13_pt_shape_check.C("nominal", 5)'     any other number of equal bins between 0 and cutPairPtMax
//
// STEP 13. Check of the generated pT shape against the coherent phi data. A DIAGNOSTIC: nothing
// in the bin-by-bin result depends on it. The nominal generated pT shape of the coherent MC is the
// rho shape of step 12,
//     dN/dpT ~ pT * exp(-b * pT^2) * [1 - c * exp(-pT^2 / (2 s^2))]
// Here the slope b is scanned for the value at which the reconstructed coherent phi MC matches the
// data pT distribution best. c and s (the suppression at very low pT, from the interference of the
// two nuclei) stay fixed to the rho values. Only b is scanned; the b of the rho itself (rho_b) is
// marked for comparison.
// (Copy of mc_analysis/step1_coherent/b_pt_weight_scan.C.)
//
// MC: generated flat in pT, so a pair gets the weight
//         w * mcPt * exp(-b * mcPt^2) * [1 - c * exp(-mcPt^2 / (2 s^2))]
//     with mcPt the GENERATED pair pT and w the event weight of step 11. For every b on a grid, the
//     selected MC pairs are counted in bins of RECONSTRUCTED pT ("rc"). The selection is the one of
//     step 14 (cuts.h). No rapidity weight is applied (the generated rapidity is flat).
//
// Data: tree uls of the data skim, pileup weight w. In every pT bin the background is subtracted
//     as in step 5:
//         S = W_win - R * W_out
//     W_win = sum of w in the mass window, W_out = sum of w outside it, R = B_win / B_out from the
//     fit of all pairs (R_nominal of step 5).
//
// chi2(b) = sum over bins of (S - N * rc)^2 / variance
//     N        scales the MC to the total data signal
//     variance the expected fluctuation of S in the bin, not the observed one, so that bins with
//              few or no pairs are handled correctly:
//                  k * (N * rc + R * W_out) + R^2 * sum(w^2 outside the window)
//              k = sum(w^2) / sum(w) of the data pairs in the mass window
//     ndf      = bins - 2 (N and b)
// The MC statistical error is negligible.
//
// Three references are compared with the data in the same way, each with ndf = bins - 1:
//     the MC without any pT weight (flat generated pT),
//     the MC weighted with the measured rho pT histogram (rho_pt_y05_tof of step 12), and
//     the MC weighted with the STARlight coherent phi pT histogram (PtKa in ../../mc/starlight.root;
//     Au+Au, XnXn, narrow resonance, interference on, 100k generated phi in |y| < 0.5).
//
// Reads
//   minitreeFile                                                 tree mc (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz (step 11)
//   output/<variation>/data_skim/skim.root                       tree uls (step 4)
//   output/<variation>/yield_2d/yield_2d.root                    R_nominal (step 5)
//   output/<variation>/pt_shape_rho/pt_shape_rho.root            rho_b, rho_c, rho_s, rho_pt_y05_tof (step 12)
//   ../../mc/starlight.root                                      PtKa (generator-level reference; see starlightFileName below)
// Writes, in output/<variation>/pt_shape_check/   (file names get _analysis_bins or _<N>bins for other binnings)
//   pt_shape_check.root   TParameter<double> best_b, b_low, b_high (chi2 < minimum + 1; -1 if outside the grid),
//                         rho_b, chi2_best, chi2_rho_b; TGraph chi2_vs_b; the data and MC pT histograms
//   pt_shape_check.pdf/.png   chi2 against b (left); data and reconstructed MC per pT bin (right)
//   pt_shape_check.txt        the numbers
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraph.h"
#include "TLine.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TMath.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"

void step13_pt_shape_check(TString variation = "nominal", int nUniformBins = 10)
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pt_shape_check");

    // The MC hit count includes the vertex: data nhits >= N is getNhitsFit() >= N + 1.
    const int nHitsFitMin = cutNHitsMin + 1;

    // STARlight coherent phi, generated pair pT (histogram PtKa). An MC-side reference file that is
    // not listed in inputs.h; it is only drawn and compared here, nothing else in the chain uses it.
    const char *starlightFileName = "../../mc/starlight.root";

    // ---------------------------------------------------------------------------------
    // Bins of reconstructed pT for the comparison
    //   nUniformBins = 0: the analysis bins of cuts.h;  otherwise: that many equal bins from 0 to cutPairPtMax
    // ---------------------------------------------------------------------------------
    const int maxScanBins = 50;
    int nScanBins = 0;
    double scanEdges[maxScanBins + 1];
    if (nUniformBins == 0)
    {
        nScanBins = nPtBins;
        for (int e = 0; e <= nScanBins; e++) scanEdges[e] = ptEdges[e];
    }
    else
    {
        nScanBins = nUniformBins;
        if (nScanBins > maxScanBins) nScanBins = maxScanBins;
        for (int e = 0; e <= nScanBins; e++) scanEdges[e] = cutPairPtMax * e / nScanBins;
    }
    TString tag = nUniformBins == 0 ? "_analysis_bins" : (nUniformBins == 10 ? "" : Form("_%dbins", nUniformBins));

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
    TH1D *dataWin = new TH1D("data_w_window", ";pair p_{T} [GeV/c];sum of w", nScanBins, scanEdges);
    TH1D *dataOut = new TH1D("data_w_outside", ";pair p_{T} [GeV/c];sum of w", nScanBins, scanEdges);
    dataWin->Sumw2();
    dataOut->Sumw2();

    TFile *dataSkim = TFile::Open("output/" + variation + "/data_skim/skim.root");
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
    TFile *yieldFile = TFile::Open("output/" + variation + "/yield_2d/yield_2d.root");
    TParameter<double> *rParameter = (TParameter<double> *)yieldFile->Get("R_nominal");
    double R = rParameter->GetVal();

    // Signal per bin, S = W_win - R W_out, and k = sum(w^2) / sum(w) of the window pairs.
    gROOT->cd();
    TH1D *dataPt = new TH1D("data_pt", ";pair p_{T} [GeV/c];pairs per bin", nScanBins, scanEdges);
    double sumWWin = 0, sumW2Win = 0, totalSignal = 0;
    for (int bin = 1; bin <= nScanBins; bin++)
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
    // Coherent rho, from step 12: shape parameters and the pT histogram
    // ---------------------------------------------------------------------------------
    TFile *rhoFile = TFile::Open("output/" + variation + "/pt_shape_rho/pt_shape_rho.root");
    double rhoB = ((TParameter<double> *)rhoFile->Get("rho_b"))->GetVal(); // slope of the rho
    double rhoC = ((TParameter<double> *)rhoFile->Get("rho_c"))->GetVal(); // depth of the low-pT suppression
    double rhoS = ((TParameter<double> *)rhoFile->Get("rho_s"))->GetVal(); // its width [GeV/c]
    gROOT->cd();
    TH1D *rhoHist = (TH1D *)rhoFile->Get("rho_pt_y05_tof")->Clone("rho_pt_histogram");

    // ---------------------------------------------------------------------------------
    // STARlight coherent phi: generated pair pT histogram, 0 to 0.15 GeV/c
    // ---------------------------------------------------------------------------------
    TFile *starlightFile = TFile::Open(starlightFileName);
    gROOT->cd();
    TH1F *starlightHist = (TH1F *)starlightFile->Get("PtKa")->Clone("starlight_pt_histogram");

    // ---------------------------------------------------------------------------------
    // Event weights (step 11)
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open("output/" + variation + "/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(minitreeFile);
    TTree *tree = (TTree *)file->Get("mc");

    Int_t run;                                      // zero-bias run, -999 if not in the good-run data
    Float_t zdcRate;                                // ZDC coincidence rate of the zero-bias event [Hz]
    Float_t mcVz;                                   // generated vertex z [cm]
    Float_t mcPt;                                   // generated pair pT
    Int_t bbcEast, bbcWest;                         // BBC veto bits
    Int_t nPrimVertices, nStoredVertices, nPrimSum; // event multiplicity
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;         // reconstructed pair and its vertex
    Int_t kpNHitsFit, kmNHitsFit;                   // reconstructed kaons
    Float_t kpVx, kpVy, kpVz;                       // reconstructed vertex [cm]
    Float_t rcMass, rcPt, rcY;                      // reconstructed pair

    tree->SetBranchStatus("*", 0); // everything off, then on what is used
    tree->SetBranchStatus("run", 1);
    tree->SetBranchStatus("zdc_rate", 1);
    tree->SetBranchStatus("mc_vz", 1);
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

    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("mc_vz", &mcVz);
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
    double rcSum[nB][maxScanBins];
    double rcFlat[maxScanBins];
    double rcRhoHist[maxScanBins];
    double rcStarlight[maxScanBins];
    for (int bin = 0; bin < nScanBins; bin++)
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

        // Event weight (step 11), looked up as in step 14.
        double wRunZdc = 0; // stays 0 if the zero-bias run is not in the good-run data
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double wVz = vzWeight->Interpolate(mcVz);
        double w = wRunZdc * wVz;
        if (w == 0) continue;

        // The data cuts.
        bool passBoth = rcBoth == 1;                                            // both kaons have a reco track
        bool passSameVertex = rcSameVertex == 1;                                // on one vertex
        bool passVertexMult = kpVtxNPrim == 2;                                  // that vertex has 2 primary tracks
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;     // exactly 2 primary tracks in the event
        bool passBbc = passBbcVeto(bbcEast != 0, bbcWest != 0);       // BBC veto of the zero-bias event (cutBbcVeto in cuts.h)
        if (!cutRequireNPrim2) passNPrim = true;                                // switched off in cuts.h
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin; // track quality
        bool passVz = std::abs(kpVz - cutVzCentre) <= cutVzHalfWidth;           // reconstructed vertex z
        bool passVr = std::hypot(kpVx, kpVy) <= cutVrMax;                       // reconstructed vertex r
        bool passY = std::abs(rcY) < cutPairYMax;                               // pair rapidity
        bool passMass = rcMass > cutMassWindowLow && rcMass < cutMassWindowHigh; // phi mass window
        bool passPt = rcPt <= cutPairPtMax;                                     // coherent pair pT

        if (!passBoth) continue;
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        // Reconstructed pT bin of the pair: 0 .. nScanBins - 1
        int bin = dataPt->FindBin(rcPt) - 1;
        if (bin < 0 || bin >= nScanBins) continue;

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
        for (int bin = 0; bin < nScanBins; bin++) totalMC += rcSum[kB][bin];
        norm[kB] = totalSignal / totalMC;

        chi2[kB] = 0;
        for (int bin = 0; bin < nScanBins; bin++)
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
    for (int bin = 0; bin < nScanBins; bin++) totalFlat += rcFlat[bin];
    double normFlat = totalSignal / totalFlat;
    double chi2Flat = 0;
    for (int bin = 0; bin < nScanBins; bin++)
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
    for (int bin = 0; bin < nScanBins; bin++) totalRhoHist += rcRhoHist[bin];
    double normRhoHist = totalSignal / totalRhoHist;
    double chi2RhoHist = 0;
    for (int bin = 0; bin < nScanBins; bin++)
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
    for (int bin = 0; bin < nScanBins; bin++) totalStarlight += rcStarlight[bin];
    double normStarlight = totalSignal / totalStarlight;
    double chi2Starlight = 0;
    for (int bin = 0; bin < nScanBins; bin++)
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
    // Print and write the numbers
    // ---------------------------------------------------------------------------------
    const int ndf = nScanBins - 2;
    FILE *summary = fopen(outDir + "pt_shape_check" + tag + ".txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# pT shape check, %s, variation %s\n", sampleName, variation.Data());
        fprintf(out, "\ncoherent phi: scan of b in dN/dpT ~ pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))], %d bins of reconstructed pT\n", nScanBins);
        fprintf(out, "from the rho: c = %.3f, s = %.1f MeV/c (fixed), b = %.0f (for comparison)\n", rhoC, 1000 * rhoS, rhoB);
        fprintf(out, "data: R = %.4f, k = %.3f, total signal = %.2f pairs\n", R, k, totalSignal);
        fprintf(out, "%8s %8s    rc per bin, scaled to the data\n", "b", "chi2");
        for (int kB = 0; kB < nB; kB += 5)
        {
            fprintf(out, "%8.0f %8.2f   ", bValue[kB], chi2[kB]);
            for (int bin = 0; bin < nScanBins; bin++) fprintf(out, " %5.2f", norm[kB] * rcSum[kB][bin]);
            fprintf(out, "\n");
        }
        fprintf(out, "%8s %8.2f   ", "no wgt", chi2Flat);
        for (int bin = 0; bin < nScanBins; bin++) fprintf(out, " %5.2f", normFlat * rcFlat[bin]);
        fprintf(out, "\n%8s %8.2f   ", "rho hist", chi2RhoHist);
        for (int bin = 0; bin < nScanBins; bin++) fprintf(out, " %5.2f", normRhoHist * rcRhoHist[bin]);
        fprintf(out, "\n%8s %8.2f   ", "starlight", chi2Starlight);
        for (int bin = 0; bin < nScanBins; bin++) fprintf(out, " %5.2f", normStarlight * rcStarlight[bin]);
        fprintf(out, "\n%8s %8s   ", "data S", "");
        for (int bin = 0; bin < nScanBins; bin++) fprintf(out, " %5.2f", dataPt->GetBinContent(bin + 1));
        fprintf(out, "\n%8s %8s   ", "+-", "");
        for (int bin = 0; bin < nScanBins; bin++) fprintf(out, " %5.2f", dataPt->GetBinError(bin + 1));
        fprintf(out, "\n\n");
        fprintf(out, "best b = %.0f (GeV/c)^-2, chi2/ndf = %.2f/%d, p = %.2f\n", bBest, chi2Best, ndf, TMath::Prob(chi2Best, ndf));
        if (bLow >= 0) fprintf(out, "chi2 < minimum + 1 from b = %.0f", bLow);
        else fprintf(out, "chi2 < minimum + 1 from below b = %.0f", bValue[0]);
        if (bHigh >= 0) fprintf(out, " to %.0f\n", bHigh);
        else fprintf(out, " to above %.0f\n", bValue[nB - 1]);
        fprintf(out, "at the rho value b = %.0f (grid point %.0f): chi2/ndf = %.2f/%d, p = %.2f\n", rhoB, bValue[kRho], chi2[kRho], nScanBins - 1,
                TMath::Prob(chi2[kRho], nScanBins - 1));
        fprintf(out, "references: no pT weight: chi2/ndf = %.2f/%d;  rho pT histogram: chi2/ndf = %.2f/%d\n", chi2Flat, nScanBins - 1, chi2RhoHist,
                nScanBins - 1);
        fprintf(out, "            STARlight phi pT histogram: chi2/ndf = %.2f/%d, p = %.2f\n", chi2Starlight, nScanBins - 1,
                TMath::Prob(chi2Starlight, nScanBins - 1));
        fprintf(out, "\n# saved\nbest_b = %.6f, b_low = %.6f, b_high = %.6f, rho_b = %.6f (GeV/c)^-2, chi2_best = %.6f, chi2_rho_b = %.6f\n", bBest, bLow,
                bHigh, rhoB, chi2Best, chi2[kRho]);
    }
    fclose(summary);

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
    scan->SetTitle(Form("coherent #phi, %d p_{T} bins: #chi^{2} of rc against data;b [(GeV/c)^{-2}];#chi^{2}", nScanBins));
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
    for (int bin = 0; bin < nScanBins; bin++)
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

    canvas->Print(outDir + "pt_shape_check" + tag + ".pdf");
    canvas->Print(outDir + "pt_shape_check" + tag + ".png");

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "pt_shape_check" + tag + ".root", "RECREATE");
    TParameter<double>("best_b", bBest).Write();          // parabola through the three grid points around the minimum
    TParameter<double>("b_low", bLow).Write();            // chi2 = minimum + 1, lower side; -1: outside the grid
    TParameter<double>("b_high", bHigh).Write();          // chi2 = minimum + 1, upper side; -1: outside the grid
    TParameter<double>("rho_b", rhoB).Write();            // the nominal slope (step 12)
    TParameter<double>("chi2_best", chi2Best).Write();    // chi2 at best_b, ndf = bins - 2
    TParameter<double>("chi2_rho_b", chi2[kRho]).Write(); // chi2 at the grid point closest to rho_b, ndf = bins - 1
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
    outFile->Close();
}
