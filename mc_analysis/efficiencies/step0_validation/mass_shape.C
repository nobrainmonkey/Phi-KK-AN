// Run from mc_analysis/efficiencies/step0_validation/:
//     root -l -b -q 'mass_shape.C(0)'     coherent   -> mass_shape_coherent.pdf/.png/.root
//     root -l -b -q 'mass_shape.C(1)'     incoherent -> mass_shape_incoherent.pdf/.png/.root
//
// Why the reconstructed MC mass peak looks the way it does, and whether data can tell.
// MC: ../minitree/minitree.root, all analysis cuts except the mass window, weight w.
// Data: ../../../data_analysis/hist_<sample>.root, uls_mass_all (pileup weighted).
//
// Panels:
//   1  generated mass of all generated pairs and of the selected pairs (same area):
//      the selection prefers high mass (faster kaons), so it reshapes the line.
//   2  reconstructed - generated mass of the selected pairs: shift (energy loss) and resolution.
//   3  reconstructed mass of the selected pairs, next to their generated mass.
//   4  data mass spectrum with three fits (weighted likelihood, as data_analysis/mass_fit_yield/yield_2d.C):
//        Voigtian + q^a e^{-bq}                     (the data fit)
//        MC reco shape + q^a e^{-bq}                (shape fixed, only the yield free)
//        MC reco shape shifted by delta + q^a e^{-bq}
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "Math/MinimizerOptions.h"
#include "Math/IntegratorOptions.h"
#include <cmath>
#include <cstdio>

const double mK = 0.493677;  // GeV/c^2
double dataBinWidth = 0;     // GeV/c^2, set in the macro
TH1D *mcShape = nullptr;     // reconstructed MC mass, normalized to unit area (density per GeV/c^2)

// Voigtian signal, pairs per data bin. par: yield, mass, sigma, Gamma.
double SignalVoigt(double *x, double *par) { return dataBinWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]); }

// MC-shape signal, pairs per data bin. par: yield, shift delta (data mass = MC mass + delta).
double SignalMC(double *x, double *par)
{
    double m = x[0] - par[1];
    if (m <= mcShape->GetXaxis()->GetBinCenter(1) || m >= mcShape->GetXaxis()->GetBinCenter(mcShape->GetNbinsX())) return 0;
    return dataBinWidth * par[0] * mcShape->Interpolate(m);
}

// Background q^a e^{-bq}, q = M - 2 m_K.
double Background(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}

double TotalVoigt(double *x, double *par) { return SignalVoigt(x, par) + Background(x, &par[4]); }
double TotalMC(double *x, double *par) { return SignalMC(x, par) + Background(x, &par[2]); }

void mass_shape(int wantedSample = 0)
{
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    ROOT::Math::IntegratorOneDimOptions::SetDefaultIntegrator("Gauss"); // bin integrals of the MC histogram shape: no GSL roundoff warnings
    const char *sampleName = wantedSample == 0 ? "coherent" : "incoherent";

    // ---------------------------------------------------------------------------------
    // Cuts (as ../minitree/minitree_skimmer.C)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45;     // cm
    const double vrMax = 5;                           // cm
    const int nHitsFitMin = 21;
    const double pairYMax = 0.5;
    const double windowLow = 1.00, windowHigh = 1.04; // GeV/c^2
    const double cohPairPtMax = 0.1;
    const double incPairPtMin = 0.3, incPairPtMax = 0.9;

    // ---------------------------------------------------------------------------------
    // Data mass spectrum
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open(Form("../../../data_analysis/hist_%s.root", sampleName));
    TH1D *dataMass = (TH1D *)dataFile->Get("uls_mass_all");
    dataBinWidth = dataMass->GetBinWidth(1);
    double fitMin = dataMass->GetXaxis()->GetXmin(), fitMax = dataMass->GetXaxis()->GetXmax();

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");
    Int_t sample, bbcEast, bbcWest, nPrimVertices, nStoredVertices, nPrimSum;
    Int_t rcBoth, rcSameVertex, kpVtxNPrim, kpNHitsFit, kmNHitsFit;
    Float_t w, mcVz, mcMass, rcMass, rcPt, rcY, kpVx, kpVy, kpVz;
    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("sample", 1);
    tree->SetBranchStatus("w", 1);
    tree->SetBranchStatus("bbc_east", 1);
    tree->SetBranchStatus("bbc_west", 1);
    tree->SetBranchStatus("n_prim_vertices", 1);
    tree->SetBranchStatus("n_stored_vertices", 1);
    tree->SetBranchStatus("n_prim_sum", 1);
    tree->SetBranchStatus("mc_vz", 1);
    tree->SetBranchStatus("mc_mass", 1);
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
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_mass", &mcMass);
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
    // Histograms
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    const int nFine = 320; // 0.25 MeV bins
    TH1D *genAll = new TH1D("gen_mass_all", ";M_{KK} [GeV/c^{2}];unit area", nFine, 0.98, 1.06);
    TH1D *genSelected = new TH1D("gen_mass_selected", ";M_{KK} [GeV/c^{2}];unit area", nFine, 0.98, 1.06);
    TH1D *recSelected = new TH1D("rec_mass_selected", ";M_{KK} [GeV/c^{2}];unit area", nFine, 0.98, 1.06);
    TH1D *delta = new TH1D("rec_minus_gen_mass", ";reconstructed - generated M_{KK} [MeV/c^{2}];weighted pairs", 240, -30, 30);
    genAll->Sumw2();
    genSelected->Sumw2();
    recSelected->Sumw2();
    delta->Sumw2();

    // ---------------------------------------------------------------------------------
    // Loop
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != wantedSample) continue;

        bool inDenominator = std::abs(mcVz - vzCentre) <= vzHalfWidth;
        if (inDenominator) genAll->Fill(mcMass, w);

        bool passBoth = rcBoth == 1;
        bool passSameVertex = rcSameVertex == 1;
        bool passVertexMult = kpVtxNPrim == 2;
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;
        bool passBbc = bbcEast == 0 && bbcWest == 0;
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;
        bool passVz = std::abs(kpVz - vzCentre) <= vzHalfWidth;
        bool passVr = std::hypot(kpVx, kpVy) <= vrMax;
        bool passY = std::abs(rcY) < pairYMax;
        bool passPt = false;
        if (wantedSample == 0) passPt = rcPt <= cohPairPtMax;
        if (wantedSample == 1) passPt = rcPt > incPairPtMin && rcPt < incPairPtMax;
        if (!passBoth || !passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr || !passY || !passPt) continue;
        // no mass-window cut: the shape is what is studied

        genSelected->Fill(mcMass, w);
        recSelected->Fill(rcMass, w);
        delta->Fill(1000 * (rcMass - mcMass), w);
    }

    // ---------------------------------------------------------------------------------
    // Numbers
    // ---------------------------------------------------------------------------------
    // Relative acceptance against generated mass, normalized to 1 at the phi mass.
    int binLow = genAll->FindBin(1.0050), binPeak = genAll->FindBin(1.0195), binHigh = genAll->FindBin(1.0350);
    int half = 4; // +- 1 MeV
    double accLow = genSelected->Integral(binLow - half, binLow + half) / genAll->Integral(binLow - half, binLow + half);
    double accPeak = genSelected->Integral(binPeak - half, binPeak + half) / genAll->Integral(binPeak - half, binPeak + half);
    double accHigh = genSelected->Integral(binHigh - half, binHigh + half) / genAll->Integral(binHigh - half, binHigh + half);

    // Core of reconstructed - generated mass.
    TF1 *core = new TF1("core", "gaus", delta->GetMean() - delta->GetRMS(), delta->GetMean() + delta->GetRMS());
    delta->Fit(core, "RQ0");

    double fractionInWindow = recSelected->Integral(recSelected->FindBin(windowLow + 1e-6), recSelected->FindBin(windowHigh - 1e-6)) /
                              recSelected->Integral();

    printf("\n%s MC, selected pairs (all cuts except the mass window)\n", sampleName);
    printf("  acceptance relative to M = 1.0195:  M = 1.005: %.2f   M = 1.035: %.2f\n", accLow / accPeak, accHigh / accPeak);
    printf("  generated mass of the selected pairs:     mean %.2f MeV, RMS %.2f MeV\n", 1000 * genSelected->GetMean(), 1000 * genSelected->GetRMS());
    printf("  reconstructed mass of the selected pairs: mean %.2f MeV, RMS %.2f MeV, maximum at %.2f MeV\n", 1000 * recSelected->GetMean(),
           1000 * recSelected->GetRMS(), 1000 * recSelected->GetBinCenter(recSelected->GetMaximumBin()));
    printf("  reconstructed - generated mass: mean %.2f MeV, RMS %.2f MeV, Gaussian core mean %.2f, sigma %.2f MeV\n", delta->GetMean(),
           delta->GetRMS(), core->GetParameter(1), core->GetParameter(2));
    printf("  fraction of the reconstructed shape inside %.2f - %.2f: %.4f\n", windowLow, windowHigh, fractionInWindow);

    // ---------------------------------------------------------------------------------
    // MC shape for the data fit: unit area, density per GeV/c^2
    // ---------------------------------------------------------------------------------
    mcShape = (TH1D *)recSelected->Clone("mc_shape");
    mcShape->Scale(1. / mcShape->Integral() / mcShape->GetBinWidth(1));

    // ---------------------------------------------------------------------------------
    // Fits to the data mass spectrum
    // ---------------------------------------------------------------------------------
    double startYield = wantedSample == 0 ? 50 : 200;

    TF1 *fVoigt = new TF1("f_voigt", TotalVoigt, fitMin, fitMax, 7);
    fVoigt->SetParameters(startYield, 1.019, 0.004, 0.004249, 50, 1, 5);
    fVoigt->FixParameter(3, 0.004249);
    fVoigt->SetParLimits(1, 1.010, 1.030);
    fVoigt->SetParLimits(2, 0.0005, 0.02);
    TFitResultPtr resultVoigt = dataMass->Fit(fVoigt, "WLSRQI0");

    TF1 *fMC = new TF1("f_mc", TotalMC, fitMin, fitMax, 5);
    fMC->SetParameters(startYield, 0, fVoigt->GetParameter(4), fVoigt->GetParameter(5), fVoigt->GetParameter(6));
    fMC->FixParameter(1, 0); // no shift
    TFitResultPtr resultMC = dataMass->Fit(fMC, "WLSRQI0");

    TF1 *fMCShift = new TF1("f_mc_shift", TotalMC, fitMin, fitMax, 5);
    fMCShift->SetParameters(fMC->GetParameter(0), 0.001, fMC->GetParameter(2), fMC->GetParameter(3), fMC->GetParameter(4));
    fMCShift->SetParLimits(1, -0.010, 0.010);
    TFitResultPtr resultMCShift = dataMass->Fit(fMCShift, "WLSRQI0");

    printf("\ndata fits (weighted likelihood), %s\n", sampleName);
    printf("  %-28s %10s %10s %14s %14s\n", "signal shape", "-2 ln L", "chi2/ndf", "yield", "extra");
    printf("  %-28s %10.2f %7.1f/%-3d %7.1f +- %4.1f   M = %.2f, sigma = %.2f +- %.2f MeV\n", "Voigtian", 2 * resultVoigt->MinFcnValue(),
           fVoigt->GetChisquare(), fVoigt->GetNDF(), fVoigt->GetParameter(0), fVoigt->GetParError(0), 1000 * fVoigt->GetParameter(1),
           1000 * fVoigt->GetParameter(2), 1000 * fVoigt->GetParError(2));
    printf("  %-28s %10.2f %7.1f/%-3d %7.1f +- %4.1f\n", "MC shape", 2 * resultMC->MinFcnValue(), fMC->GetChisquare(), fMC->GetNDF(),
           fMC->GetParameter(0), fMC->GetParError(0));
    printf("  %-28s %10.2f %7.1f/%-3d %7.1f +- %4.1f   delta = %.2f +- %.2f MeV\n", "MC shape, shifted", 2 * resultMCShift->MinFcnValue(),
           fMCShift->GetChisquare(), fMCShift->GetNDF(), fMCShift->GetParameter(0), fMCShift->GetParError(0),
           1000 * fMCShift->GetParameter(1), 1000 * fMCShift->GetParError(1));
    printf("  (the Voigtian yield is over the full line shape; the MC-shape yield is over the truncated generated range)\n");

    // ---------------------------------------------------------------------------------
    // Plot
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 1000);
    canvas->Divide(2, 2);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);

    // 1: generated mass, all and selected
    canvas->cd(1);
    gPad->SetLeftMargin(0.13);
    TH1D *genAllNorm = (TH1D *)genAll->Clone("gen_all_norm");
    TH1D *genSelectedNorm = (TH1D *)genSelected->Clone("gen_selected_norm");
    genAllNorm->Rebin(4);
    genSelectedNorm->Rebin(4);
    genAllNorm->Scale(1. / genAllNorm->Integral());
    genSelectedNorm->Scale(1. / genSelectedNorm->Integral());
    genAllNorm->SetLineColor(kBlack);
    genSelectedNorm->SetLineColor(kRed);
    genAllNorm->SetMaximum(1.35 * genAllNorm->GetMaximum());
    genAllNorm->Draw("HIST");
    genSelectedNorm->Draw("HIST SAME");
    TLegend *legend1 = new TLegend(0.50, 0.72, 0.89, 0.88);
    legend1->SetBorderSize(0);
    legend1->AddEntry(genAllNorm, "generated, all pairs", "l");
    legend1->AddEntry(genSelectedNorm, "generated, selected pairs", "l");
    legend1->Draw();
    text.DrawLatex(0.13, 0.92, Form("%s MC: generated mass", sampleName));
    text.DrawLatex(0.50, 0.66, Form("acceptance / acceptance(1.0195):"));
    text.DrawLatex(0.50, 0.61, Form("M = 1.005: %.2f,  M = 1.035: %.2f", accLow / accPeak, accHigh / accPeak));

    // 2: reconstructed - generated
    canvas->cd(2);
    gPad->SetLeftMargin(0.13);
    delta->SetLineColor(kBlack);
    delta->Draw("HIST");
    core->SetLineColor(kRed);
    core->Draw("SAME");
    text.DrawLatex(0.13, 0.92, "selected pairs: reconstructed - generated mass");
    text.DrawLatex(0.16, 0.84, Form("mean %.2f MeV, RMS %.2f MeV", delta->GetMean(), delta->GetRMS()));
    text.DrawLatex(0.16, 0.79, Form("core: mean %.2f, #sigma %.2f MeV", core->GetParameter(1), core->GetParameter(2)));

    // 3: reconstructed mass next to the generated mass of the same pairs
    canvas->cd(3);
    gPad->SetLeftMargin(0.13);
    TH1D *recSelectedNorm = (TH1D *)recSelected->Clone("rec_selected_norm");
    recSelectedNorm->Rebin(4);
    recSelectedNorm->Scale(1. / recSelectedNorm->Integral());
    recSelectedNorm->SetLineColor(kBlue);
    recSelectedNorm->SetMaximum(1.35 * TMath::Max(recSelectedNorm->GetMaximum(), genSelectedNorm->GetMaximum()));
    recSelectedNorm->Draw("HIST");
    genSelectedNorm->Draw("HIST SAME");
    TLegend *legend3 = new TLegend(0.50, 0.72, 0.89, 0.88);
    legend3->SetBorderSize(0);
    legend3->AddEntry(genSelectedNorm, "generated, selected pairs", "l");
    legend3->AddEntry(recSelectedNorm, "reconstructed, selected pairs", "l");
    legend3->Draw();
    text.DrawLatex(0.13, 0.92, Form("%s MC: reconstructed mass", sampleName));
    text.DrawLatex(0.50, 0.66, Form("mean %.2f MeV, RMS %.2f MeV", 1000 * recSelected->GetMean(), 1000 * recSelected->GetRMS()));

    // 4: data with the three fits
    canvas->cd(4);
    gPad->SetLeftMargin(0.13);
    dataMass->SetMarkerStyle(20);
    dataMass->SetMarkerSize(0.7);
    dataMass->SetLineColor(kBlack);
    dataMass->GetXaxis()->SetRangeUser(fitMin, 1.08);
    dataMass->SetMaximum(1.6 * dataMass->GetMaximum());
    dataMass->Draw("E");
    fVoigt->SetLineColor(kBlack);
    fVoigt->SetLineStyle(2);
    fVoigt->SetNpx(1000);
    fMC->SetLineColor(kBlue);
    fMC->SetNpx(1000);
    fMCShift->SetLineColor(kRed);
    fMCShift->SetNpx(1000);
    fVoigt->Draw("SAME");
    fMC->Draw("SAME");
    fMCShift->Draw("SAME");
    TLegend *legend4 = new TLegend(0.36, 0.66, 0.89, 0.88);
    legend4->SetBorderSize(0);
    legend4->SetFillStyle(0);
    legend4->AddEntry(dataMass, "data, pileup weighted", "lp");
    legend4->AddEntry(fVoigt, Form("Voigtian: #sigma = %.1f MeV, -2lnL = %.1f", 1000 * fVoigt->GetParameter(2), 2 * resultVoigt->MinFcnValue()), "l");
    legend4->AddEntry(fMC, Form("MC shape: -2lnL = %.1f", 2 * resultMC->MinFcnValue()), "l");
    legend4->AddEntry(fMCShift, Form("MC shape + %.1f MeV: -2lnL = %.1f", 1000 * fMCShift->GetParameter(1), 2 * resultMCShift->MinFcnValue()), "l");
    legend4->Draw();
    text.DrawLatex(0.13, 0.92, Form("%s data, signal shape + q^{a}e^{-bq}", sampleName));

    canvas->Print(Form("mass_shape_%s.pdf", sampleName));
    canvas->Print(Form("mass_shape_%s.png", sampleName));

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("mass_shape_%s.root", sampleName), "RECREATE");
    genAll->Write();
    genSelected->Write();
    recSelected->Write();
    delta->Write();
    mcShape->Write();
    dataMass->Write("data_mass");
    out->Close();
}
