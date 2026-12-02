// Run from results/incoherent/:
//     root -l -b -q 'step15_pt_shape.C("nominal")'        the 7 analysis bins of cuts.h (nominal)  -> pt_shape.root/.pdf/.png/.txt
//     root -l -b -q 'step15_pt_shape.C("nominal", 12)'    12 equal data bins between cutPairPtMin and cutPairPtMax, for comparison
//                                                         -> pt_shape_12bins.root/.pdf/.png/.txt   (any other number works the same way)
//
// STEP 15. Generated pT shape of the incoherent phi. The MC is generated flat in pair pT; the
// real spectrum is taken as
//     dN/dpT ~ pT * exp(-b * pT^2)
// and b is the value for which the reconstructed MC matches the data pT distribution best.
// (Copy of mc_analysis/step2_incoherent/b_pt_weight_scan.C. Changes: inputs from this chain, the
//  MC event weight is looked up as in step 16 instead of read from a branch, cuts from cuts.h.)
//
// Reads
//   output/<variation>/data_skim/skim.root                       tree uls: pair_pt, w, in_window (step 4)
//   output/<variation>/yield_2d/yield_2d.root                    R_nominal: sideband ratio (step 5)
//   output/<variation>/pt_shape_rho/pt_shape_rho.root            rho_b, rho_pt_y05_tof: the reference (step 14)
//   minitreeFile                                                 tree mc (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz (step 11)
//   output/<variation>/pid_mc_weight/pid_friend.root             tree pid, branch pid_p (step 13)
// Writes, in output/<variation>/pt_shape/
//   pt_shape.root       TParameter<double> best_b, b_low, b_high [(GeV/c)^-2] (and rho_b, the reference);
//                       TGraph chi2_vs_b; the data and the reconstructed MC per pT bin
//   pt_shape.pdf/.png   chi2 against b; data and reconstructed MC per pT bin
//   pt_shape.txt        the numbers
//
// Method
//   Data, per bin of reconstructed pT:  signal = W_window - R * W_outside   (sums of the pileup weight w,
//       inside and outside the phi mass window; R from step 5).
//   MC, per bin of reconstructed pT, for every b on a grid 0, 0.05, ..., 8 (GeV/c)^-2:
//       sum over the selected pairs of   event weight * pid_p * mcPt * exp(-b mcPt^2),   mcPt = GENERATED pair pT.
//       event weight = w_run_zdc(run, R) * w_vz(true vz)  (step 11);  pid_p = PID pass probability (step 13),
//       because the data have the PID cuts.
//   The MC is normalized to the total data signal, and
//       chi2(b) = sum over bins of (signal - expected)^2 / [k (expected + R W_outside) + R^2 W2_outside],
//       k = sum of w^2 / sum of w of the data in the window.
//   best_b: minimum of the grid, refined with a parabola through the three lowest points.
//   b_low, b_high: where chi2 = minimum + 1.
//   References (not used further): the b of the rho (step 14), the rho pT histogram as the shape, and no pT weight.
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

void step15_pt_shape(TString variation = "nominal", int nUniformBins = 0)
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pt_shape");

    // ---------------------------------------------------------------------------------
    // Cuts: all from cuts.h (the same selection as step 16)
    // ---------------------------------------------------------------------------------
    // The MC hit count includes the vertex: data nhits >= N is getNhitsFit() >= N + 1.
    const int nHitsFitMin = cutNHitsMin + 1;

    // ---------------------------------------------------------------------------------
    // Bins of reconstructed pT: nUniformBins = 0 -> the analysis bins of cuts.h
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
        for (int e = 0; e <= nScanBins; e++) scanEdges[e] = cutPairPtMin + (cutPairPtMax - cutPairPtMin) * e / nScanBins;
    }
    // File names: pt_shape for the analysis bins (read by step 16), pt_shape_<N>bins otherwise.
    TString tag = "";
    if (nUniformBins != 0) tag = Form("_%dbins", nUniformBins);

    // ---------------------------------------------------------------------------------
    // Grid of b values: 0.00, 0.05, 0.10, ..., 8.00 (GeV/c)^-2
    // ---------------------------------------------------------------------------------
    const int nB = 161;
    const double bStep = 0.05;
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

    // Sideband ratio R: background in the window = R * pairs outside the window (step 5)
    TFile *yieldFile = TFile::Open("output/" + variation + "/yield_2d/yield_2d.root");
    double R = ((TParameter<double> *)yieldFile->Get("R_nominal"))->GetVal();

    // Background-subtracted data per pT bin
    gROOT->cd();
    TH1D *dataPt = new TH1D("data_pt", ";pair p_{T} [GeV/c];pairs per bin", nScanBins, scanEdges);
    double sumWWin = 0, sumW2Win = 0, totalSignal = 0;
    for (int bin = 1; bin <= nScanBins; bin++)
    {
        double wWin = dataWin->GetBinContent(bin), w2Win = dataWin->GetBinError(bin) * dataWin->GetBinError(bin);
        double wOut = dataOut->GetBinContent(bin), w2Out = dataOut->GetBinError(bin) * dataOut->GetBinError(bin);
        dataPt->SetBinContent(bin, wWin - R * wOut);
        dataPt->SetBinError(bin, std::sqrt(w2Win + R * R * w2Out));
        sumWWin += wWin;
        sumW2Win += w2Win;
        totalSignal += wWin - R * wOut;
    }
    double k = sumW2Win / sumWWin;

    // ---------------------------------------------------------------------------------
    // Incoherent rho from step 14: slope b and measured pT histogram (references only)
    // ---------------------------------------------------------------------------------
    TFile *rhoFile = TFile::Open("output/" + variation + "/pt_shape_rho/pt_shape_rho.root");
    double rhoB = ((TParameter<double> *)rhoFile->Get("rho_b"))->GetVal();
    gROOT->cd();
    TH1D *rhoHist = (TH1D *)rhoFile->Get("rho_pt_y05_tof")->Clone("rho_pt_histogram");

    // ---------------------------------------------------------------------------------
    // Event weights of the MC (step 11)
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open("output/" + variation + "/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");

    // ---------------------------------------------------------------------------------
    // Minitree (incoherent sample set only)
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(minitreeFile);
    TTree *tree = (TTree *)file->Get("mc");
    // PID pass probability of every reconstructed pair: a friend tree, same entries, same order
    tree->AddFriend("pid", "output/" + variation + "/pid_mc_weight/pid_friend.root");
    Float_t pidP = 1;

    Int_t run;                                      // zero-bias run, -999 if not in the good-run data
    Float_t zdcRate;                                // ZDC coincidence rate of the zero-bias event [Hz]
    Float_t mcVz, mcPt;                             // generated
    Int_t bbcEast, bbcWest;                         // BBC veto bits
    Int_t nPrimVertices, nStoredVertices, nPrimSum; // event multiplicity
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;         // reconstructed pair and its vertex
    Int_t kpNHitsFit, kmNHitsFit;                   // reconstructed kaons
    Float_t kpVx, kpVy, kpVz;                       // reconstructed vertex [cm]
    Float_t rcMass, rcPt, rcY;                      // reconstructed pair

    tree->SetBranchStatus("*", 0); // read only the branches used below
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
    tree->SetBranchStatus("pid_p", 1);
    tree->SetBranchAddress("pid_p", &pidP); // plain branch name

    // Sums of the reconstructed MC per pT bin: for every b, without pT weight, with the rho histogram
    double rcSum[nB][maxScanBins];
    double rcFlat[maxScanBins];
    double rcRhoHist[maxScanBins];
    for (int bin = 0; bin < nScanBins; bin++)
    {
        rcFlat[bin] = 0;
        rcRhoHist[bin] = 0;
        for (int kB = 0; kB < nB; kB++) rcSum[kB][bin] = 0;
    }

    // ---------------------------------------------------------------------------------
    // Loop over the generated phi
    // ---------------------------------------------------------------------------------
    Long64_t nSelected = 0; // selected MC pairs (unweighted), for the summary
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);

        // Event weight, looked up as in step 16
        double wRunZdc = 0; // stays 0 if the zero-bias run is not in the good-run data
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double wVz = vzWeight->Interpolate(mcVz);
        double w = wRunZdc * wVz;
        if (w == 0) continue;

        // Reconstructed pair: the data cuts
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
        bool passPt = rcPt > cutPairPtMin && rcPt < cutPairPtMax;               // incoherent pair pT

        if (!passBoth) continue; // nothing reconstructed: the rc_ values are -999
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        // Bin of reconstructed pT
        int bin = dataPt->FindBin(rcPt) - 1;
        if (bin < 0 || bin >= nScanBins) continue;
        nSelected++;

        // all reconstructed sums carry the PID pass probability of the pair
        rcFlat[bin] += w * pidP;

        // reference: the measured rho pT histogram as the generated shape
        double rhoHistWeight = rhoHist->Interpolate(mcPt);
        if (rhoHistWeight < 0) rhoHistWeight = 0;
        rcRhoHist[bin] += w * rhoHistWeight * pidP;

        // every b of the grid: pT weight at the GENERATED pT
        for (int kB = 0; kB < nB; kB++)
        {
            double ptWeight = mcPt * std::exp(-bValue[kB] * mcPt * mcPt);
            rcSum[kB][bin] += w * ptWeight * pidP;
        }
    }

    // ---------------------------------------------------------------------------------
    // chi2 of every b against data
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
            double variance = k * (expected + R * wOut) + R * R * w2Out;
            chi2[kB] += (signal - expected) * (signal - expected) / variance;
        }
    }

    // Reference: no pT weight
    double totalFlat = 0;
    for (int bin = 0; bin < nScanBins; bin++) totalFlat += rcFlat[bin];
    double normFlat = totalSignal / totalFlat, chi2Flat = 0;
    for (int bin = 0; bin < nScanBins; bin++)
    {
        double signal = dataPt->GetBinContent(bin + 1);
        double expected = normFlat * rcFlat[bin];
        double wOut = dataOut->GetBinContent(bin + 1);
        double w2Out = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2Flat += (signal - expected) * (signal - expected) / variance;
    }

    // Reference: the rho pT histogram as the shape
    double totalRhoHist = 0;
    for (int bin = 0; bin < nScanBins; bin++) totalRhoHist += rcRhoHist[bin];
    double normRhoHist = totalSignal / totalRhoHist, chi2RhoHist = 0;
    for (int bin = 0; bin < nScanBins; bin++)
    {
        double signal = dataPt->GetBinContent(bin + 1);
        double expected = normRhoHist * rcRhoHist[bin];
        double wOut = dataOut->GetBinContent(bin + 1);
        double w2Out = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2RhoHist += (signal - expected) * (signal - expected) / variance;
    }

    // ---------------------------------------------------------------------------------
    // Best b (parabola refinement) and Delta chi2 = 1 interval
    // ---------------------------------------------------------------------------------
    int best = 0;
    for (int kB = 0; kB < nB; kB++)
    {
        if (chi2[kB] < chi2[best]) best = kB;
    }

    double bBest = bValue[best], chi2Best = chi2[best];
    if (best > 0 && best < nB - 1)
    {
        double yLeft = chi2[best - 1], yMid = chi2[best], yRight = chi2[best + 1];
        double curvature = yLeft - 2 * yMid + yRight;
        if (curvature > 0)
        {
            double shift = 0.5 * (yLeft - yRight) / curvature;
            bBest = bValue[best] + shift * bStep;
            chi2Best = yMid - 0.25 * (yLeft - yRight) * shift;
        }
    }

    double bLow = -1, bHigh = -1;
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

    // Grid point closest to the b of the rho
    int kRho = int(rhoB / bStep + 0.5);
    if (kRho < 0) kRho = 0;
    if (kRho > nB - 1) kRho = nB - 1;

    // ---------------------------------------------------------------------------------
    // Print and write the numbers
    // ---------------------------------------------------------------------------------
    const int ndf = nScanBins - 2;
    FILE *summary = fopen(outDir + "pt_shape" + tag + ".txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# pT shape of the %s phi, variation %s\n", sampleName, variation.Data());
        fprintf(out, "%s phi: scan of b in dN/dpT ~ pT exp(-b pT^2), %d bins of reconstructed pT\n", sampleName, nScanBins);
        fprintf(out, "data: R = %.4f, k = %.3f, total signal = %.2f pairs\n", R, k, totalSignal);
        fprintf(out, "MC: %lld selected pairs\n", nSelected);
        fprintf(out, "best b = %.4f (GeV/c)^-2, chi2/ndf = %.2f/%d, p = %.2f\n", bBest, chi2Best, ndf, TMath::Prob(chi2Best, ndf));
        fprintf(out, "chi2 < minimum + 1 from b = %.4f to %.4f\n", bLow, bHigh);
        fprintf(out, "at the rho value b = %.3f (grid %.2f): chi2/ndf = %.2f/%d, p = %.2f\n", rhoB, bValue[kRho], chi2[kRho], nScanBins - 1,
                TMath::Prob(chi2[kRho], nScanBins - 1));
        fprintf(out, "references: no pT weight: chi2/ndf = %.2f/%d;  rho pT histogram: chi2/ndf = %.2f/%d\n", chi2Flat, nScanBins - 1, chi2RhoHist,
                nScanBins - 1);
        fprintf(out, "unrounded: best_b = %.10f, b_low = %.10f, b_high = %.10f\n", bBest, bLow, bHigh);
        fprintf(out, "\npair pT [GeV/c]     data signal          rc at the best grid b (normalized to the data)\n");
        for (int bin = 0; bin < nScanBins; bin++)
            fprintf(out, "%.3f - %.3f       %7.2f +- %5.2f     %7.2f\n", scanEdges[bin], scanEdges[bin + 1], dataPt->GetBinContent(bin + 1),
                    dataPt->GetBinError(bin + 1), norm[best] * rcSum[best][bin]);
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
    scan->SetTitle(Form("incoherent #phi, %d p_{T} bins: #chi^{2} of rc against data;b [(GeV/c)^{-2}];#chi^{2}", nScanBins));
    scan->SetMarkerStyle(20);
    scan->SetMarkerSize(0.5);
    scan->Draw("ALP");
    TLine *oneSigma = new TLine(bValue[0], chi2Best + 1, bValue[nB - 1], chi2Best + 1);
    oneSigma->SetLineStyle(2);
    oneSigma->Draw();
    TLine *rhoLine = new TLine(rhoB, 0, rhoB, chi2Best + 8);
    rhoLine->SetLineColor(kBlue);
    rhoLine->SetLineStyle(2);
    rhoLine->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);
    text.DrawLatex(0.24, 0.85, "dN/dp_{T} #propto p_{T} e^{-b p_{T}^{2}}");
    text.DrawLatex(0.24, 0.78, Form("best b = %.2f (GeV/c)^{-2}, #chi^{2}/ndf = %.2f/%d", bBest, chi2Best, ndf));
    if (bLow >= 0 && bHigh >= 0) text.DrawLatex(0.24, 0.71, Form("#chi^{2}_{min} + 1: %.2f to %.2f", bLow, bHigh));
    text.SetTextColor(kBlue);
    text.DrawLatex(0.24, 0.64, Form("dashed: b of the #rho = %.2f", rhoB));
    text.SetTextColor(kBlack);

    canvas->cd(2);
    gPad->SetLeftMargin(0.12);
    TH1D *mcBest = (TH1D *)dataPt->Clone("rc_pt_best_b");
    TH1D *mcRhoB = (TH1D *)dataPt->Clone("rc_pt_rho_b");
    TH1D *mcFlat = (TH1D *)dataPt->Clone("rc_pt_no_weight");
    TH1D *mcRhoHist = (TH1D *)dataPt->Clone("rc_pt_rho_histogram");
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
    }
    dataPt->SetTitle("incoherent #phi: pairs per reconstructed p_{T} bin;pair p_{T} [GeV/c];pairs per bin");
    dataPt->SetMarkerStyle(20);
    dataPt->SetLineColor(kBlack);
    dataPt->SetMinimum(0);
    dataPt->SetMaximum(1.9 * dataPt->GetMaximum());
    dataPt->Draw("E");
    mcFlat->SetLineColor(kGray + 1);
    mcFlat->SetLineStyle(3);
    mcFlat->Draw("HIST SAME");
    mcRhoHist->SetLineColor(kGreen + 2);
    mcRhoHist->SetLineStyle(7);
    mcRhoHist->Draw("HIST SAME");
    mcRhoB->SetLineColor(kBlue);
    mcRhoB->SetLineStyle(2);
    mcRhoB->SetLineWidth(2);
    mcRhoB->Draw("HIST SAME");
    mcBest->SetLineColor(kRed);
    mcBest->SetLineWidth(2);
    mcBest->Draw("HIST SAME");
    dataPt->Draw("E SAME");

    TLegend *legend = new TLegend(0.35, 0.66, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(dataPt, "data, background subtracted", "lp");
    legend->AddEntry(mcBest, Form("rc, best b = %.2f: #chi^{2} = %.2f", bBest, chi2Best), "l");
    legend->AddEntry(mcRhoB, Form("rc, b of the #rho = %.2f: #chi^{2} = %.2f", rhoB, chi2[kRho]), "l");
    legend->AddEntry(mcRhoHist, Form("rc, #rho p_{T} histogram: #chi^{2} = %.2f", chi2RhoHist), "l");
    legend->AddEntry(mcFlat, Form("rc, no p_{T} weight: #chi^{2} = %.2f", chi2Flat), "l");
    legend->Draw();

    canvas->Print(outDir + "pt_shape" + tag + ".pdf");
    canvas->Print(outDir + "pt_shape" + tag + ".png");

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(outDir + "pt_shape" + tag + ".root", "RECREATE");
    scan->Write();
    dataPt->Write();
    dataWin->Write();
    dataOut->Write();
    mcBest->Write();
    mcRhoB->Write();
    mcFlat->Write();
    mcRhoHist->Write();
    rhoHist->Write();
    TParameter<double>("best_b", bBest).Write();
    TParameter<double>("b_low", bLow).Write();
    TParameter<double>("b_high", bHigh).Write();
    TParameter<double>("rho_b", rhoB).Write();
    out->Close();
}
