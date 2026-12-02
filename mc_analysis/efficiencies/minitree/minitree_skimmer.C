// Run from mc_analysis/efficiencies/minitree/ after make_minitree.C:
//     root -l -b -q 'minitree_skimmer.C(0)'     coherent   (sample 0, generated pair pT 0-0.15)
//     root -l -b -q 'minitree_skimmer.C(1)'     incoherent (sample 1, generated pair pT 0-1)
//
// Loop over the MC minitree with the analysis cuts as named bools. Starting point for the
// efficiency and response-matrix macros: copy it and fill histograms where marked.
// As it is, it prints the weighted cut flow and studies the reconstructed (RC) mass shape:
//   - Voigtian fit of the RC mass                                  -> rc_mass_sample<N>.pdf
//   - fit of the DATA mass spectrum with the RC template, and with the RC template
//     smeared by an extra Gaussian (scan of its width)             -> rc_template_fit_sample<N>.pdf
//
// One entry = one generated phi. Reco values are -999 when the kaon / pair is not
// reconstructed; use rc_both, not the -999.
//
// SPEED: only the branches switched on in the "branches read from disk" block are read.
// A variable whose branch is off keeps an old value. Switch on what you use.
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include "TH1F.h"
#include "TMath.h"
#include "TF1.h"
#include <cstdio>
#include "TCanvas.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "Math/MinimizerOptions.h"
#include "Math/IntegratorOptions.h"

// ---------------------------------------------------------------------------------
// Fit function for the DATA mass spectrum with the RC template (used at the end of the macro)
// ---------------------------------------------------------------------------------
const double kaonMassPDG = 0.493677; // GeV/c^2
const int nScan = 25;                // extra-smearing values: 0, 0.25, ... 6 MeV
double dataBinWidth = 0;             // GeV/c^2, set in the macro
TH1D *rcTemplate[nScan];             // RC mass shape for each extra smearing: unit area, density per GeV/c^2

// RC template + background q^a e^{-bq} (q = M - 2 m_K), in pairs per data bin.
// par[0] = signal yield, par[1], par[2], par[3] = background, par[4] = which template (fixed)
double TemplatePlusBackground(double *x, double *par)
{
    TH1D *shape = rcTemplate[int(par[4] + 0.5)];
    double first = shape->GetXaxis()->GetBinCenter(1);
    double last = shape->GetXaxis()->GetBinCenter(shape->GetNbinsX());
    double signal = 0;
    if (x[0] > first && x[0] < last) signal = dataBinWidth * par[0] * shape->Interpolate(x[0]);

    double q = x[0] - 2 * kaonMassPDG;
    double background = 0;
    if (q > 0) background = par[1] * std::pow(q, par[2]) * std::exp(-par[3] * q);

    return signal + background;
}

void minitree_skimmer(int wantedSample = 1, const char *input = "minitree.root")
{
    // ---------------------------------------------------------------------------------
    // Cuts (the data selection, see data_analysis/README.md)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45;     // cm
    const double vrMax = 5;                           // cm
    const int nHitsFitMin = 21;                       // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double windowLow = 1.00, windowHigh = 1.04; // GeV/c^2
    const double cohPairPtMax = 0.1;                  // GeV/c
    const double incPairPtMin = 0.3, incPairPtMax = 0.9;

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(input);
    TTree *tree = (TTree *)file->Get("mc");

    // event
    Int_t sample, fileIndex, run;
    Long64_t entry;
    Float_t sigmaVz, wRunZdc, wVz, w;
    Float_t zdcRate, zdcEastRate, zdcWestRate;
    Int_t bbcEast, bbcWest;
    Int_t nPrimVertices, nStoredVertices, nPrimSum;
    // generated
    Float_t mcVx, mcVy, mcVz;
    Float_t mcMass, mcPt, mcY, mcPhi, mcCosTheta;
    Float_t mcKpPt, mcKpEta, mcKpPhi;
    Float_t mcKmPt, mcKmEta, mcKmPhi;
    // reconstructed K+
    Int_t kpNMatches, kpCharge, kpNHitsFit, kpNHitsDEdx, kpNHitsPoss, kpNHits, kpTof, kpQaTruth, kpVtxId, kpVtxNPrim;
    Float_t kpPt, kpEta, kpPhi, kpDcaXY, kpDcaZ, kpDEdx, kpNSigmaKaon, kpNSigmaPion, kpVx, kpVy, kpVz;
    // reconstructed K-
    Int_t kmNMatches, kmCharge, kmNHitsFit, kmNHitsDEdx, kmNHitsPoss, kmNHits, kmTof, kmQaTruth, kmVtxId, kmVtxNPrim;
    Float_t kmPt, kmEta, kmPhi, kmDcaXY, kmDcaZ, kmDEdx, kmNSigmaKaon, kmNSigmaPion, kmVx, kmVy, kmVz;
    // reconstructed pair
    Int_t rcBoth, rcSameVertex;
    Float_t rcMass, rcPt, rcY, rcPhi, rcCosTheta;

    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("file_index", &fileIndex);
    tree->SetBranchAddress("entry", &entry);
    tree->SetBranchAddress("sigma_vz", &sigmaVz);
    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("w_run_zdc", &wRunZdc);
    tree->SetBranchAddress("w_vz", &wVz);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("zdc_east_rate", &zdcEastRate);
    tree->SetBranchAddress("zdc_west_rate", &zdcWestRate);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);

    tree->SetBranchAddress("mc_vx", &mcVx);
    tree->SetBranchAddress("mc_vy", &mcVy);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_mass", &mcMass);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_phi", &mcPhi);
    tree->SetBranchAddress("mc_costheta", &mcCosTheta);
    tree->SetBranchAddress("mc_kp_pt", &mcKpPt);
    tree->SetBranchAddress("mc_kp_eta", &mcKpEta);
    tree->SetBranchAddress("mc_kp_phi", &mcKpPhi);
    tree->SetBranchAddress("mc_km_pt", &mcKmPt);
    tree->SetBranchAddress("mc_km_eta", &mcKmEta);
    tree->SetBranchAddress("mc_km_phi", &mcKmPhi);

    tree->SetBranchAddress("rc_kp_n_matches", &kpNMatches);
    tree->SetBranchAddress("rc_kp_pt", &kpPt);
    tree->SetBranchAddress("rc_kp_eta", &kpEta);
    tree->SetBranchAddress("rc_kp_phi", &kpPhi);
    tree->SetBranchAddress("rc_kp_charge", &kpCharge);
    tree->SetBranchAddress("rc_kp_nhits_fit", &kpNHitsFit);
    tree->SetBranchAddress("rc_kp_nhits_dedx", &kpNHitsDEdx);
    tree->SetBranchAddress("rc_kp_nhits_poss", &kpNHitsPoss);
    tree->SetBranchAddress("rc_kp_nhits", &kpNHits);
    tree->SetBranchAddress("rc_kp_dca_xy", &kpDcaXY);
    tree->SetBranchAddress("rc_kp_dca_z", &kpDcaZ);
    tree->SetBranchAddress("rc_kp_dedx", &kpDEdx);
    tree->SetBranchAddress("rc_kp_nsigma_kaon", &kpNSigmaKaon);
    tree->SetBranchAddress("rc_kp_nsigma_pion", &kpNSigmaPion);
    tree->SetBranchAddress("rc_kp_tof", &kpTof);
    tree->SetBranchAddress("rc_kp_qa_truth", &kpQaTruth);
    tree->SetBranchAddress("rc_kp_vtx_id", &kpVtxId);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &kpVtxNPrim);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);

    tree->SetBranchAddress("rc_km_n_matches", &kmNMatches);
    tree->SetBranchAddress("rc_km_pt", &kmPt);
    tree->SetBranchAddress("rc_km_eta", &kmEta);
    tree->SetBranchAddress("rc_km_phi", &kmPhi);
    tree->SetBranchAddress("rc_km_charge", &kmCharge);
    tree->SetBranchAddress("rc_km_nhits_fit", &kmNHitsFit);
    tree->SetBranchAddress("rc_km_nhits_dedx", &kmNHitsDEdx);
    tree->SetBranchAddress("rc_km_nhits_poss", &kmNHitsPoss);
    tree->SetBranchAddress("rc_km_nhits", &kmNHits);
    tree->SetBranchAddress("rc_km_dca_xy", &kmDcaXY);
    tree->SetBranchAddress("rc_km_dca_z", &kmDcaZ);
    tree->SetBranchAddress("rc_km_dedx", &kmDEdx);
    tree->SetBranchAddress("rc_km_nsigma_kaon", &kmNSigmaKaon);
    tree->SetBranchAddress("rc_km_nsigma_pion", &kmNSigmaPion);
    tree->SetBranchAddress("rc_km_tof", &kmTof);
    tree->SetBranchAddress("rc_km_qa_truth", &kmQaTruth);
    tree->SetBranchAddress("rc_km_vtx_id", &kmVtxId);
    tree->SetBranchAddress("rc_km_vtx_nprim", &kmVtxNPrim);
    tree->SetBranchAddress("rc_km_vx", &kmVx);
    tree->SetBranchAddress("rc_km_vy", &kmVy);
    tree->SetBranchAddress("rc_km_vz", &kmVz);

    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    tree->SetBranchAddress("rc_phi", &rcPhi);
    tree->SetBranchAddress("rc_costheta", &rcCosTheta);

    TH1F *hRCMass = new TH1F("hRCMass", "reconstructed phi mass", 100, 0.96, 1.06);
    hRCMass->Sumw2(); // enable proper error calculation for weighted entries
    // Same RC mass in 0.25 MeV bins: the template for the fit of the data.
    TH1D *hRCTemplate = new TH1D("hRCTemplate", "reconstructed phi mass, fine bins", 480, 0.96, 1.08);
    hRCTemplate->Sumw2();

    // ---------------------------------------------------------------------------------
    // Branches read from disk: everything off, then on what the loop uses
    // ---------------------------------------------------------------------------------
    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("sample", 1);
    tree->SetBranchStatus("w", 1);
    tree->SetBranchStatus("bbc_east", 1);
    tree->SetBranchStatus("bbc_west", 1);
    tree->SetBranchStatus("n_prim_vertices", 1);
    tree->SetBranchStatus("n_stored_vertices", 1);
    tree->SetBranchStatus("n_prim_sum", 1);
    tree->SetBranchStatus("mc_vz", 1);
    tree->SetBranchStatus("mc_pt", 1);
    tree->SetBranchStatus("mc_y", 1);
    tree->SetBranchStatus("rc_kp_nhits_fit", 1);
    tree->SetBranchStatus("rc_km_nhits_fit", 1);
    tree->SetBranchStatus("rc_kp_vtx_nprim", 1);
    tree->SetBranchStatus("rc_kp_vx", 1);
    tree->SetBranchStatus("rc_kp_vy", 1);
    tree->SetBranchStatus("rc_kp_vz", 1);
    tree->SetBranchStatus("rc_both", 1);
    tree->SetBranchStatus("rc_same_vertex", 1);
    tree->SetBranchStatus("rc_mass", 1);
    tree->SetBranchStatus("rc_pt", 1);
    tree->SetBranchStatus("rc_y", 1);

    // ---------------------------------------------------------------------------------
    // Histograms: book here, call Sumw2() before filling
    // ---------------------------------------------------------------------------------

    // Cut flow: sum of w after each cut, applied in this order.
    const int nSteps = 11;
    const char *stepName[nSteps] = {"generated, |vz + 5| <= 45 (denominator)",
                                    "both kaons reconstructed",
                                    "same vertex",
                                    "vertex multiplicity 2",
                                    "N_prim == 2 in the event",
                                    "BBC veto",
                                    "nHitsFit >= 21 on both",
                                    "reco |vz + 5| <= 45",
                                    "reco vr <= 5",
                                    "|pair y| < 0.5",
                                    "pair pT"};
    double sumW[nSteps] = {};

    // ---------------------------------------------------------------------------------
    // Loop over the generated phi
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != wantedSample) continue;

        // -----------------------------------------------------------------------------
        // Generated: efficiency denominator
        // -----------------------------------------------------------------------------
        bool inDenominator = std::abs(mcVz - vzCentre) <= vzHalfWidth; // generated |vz + 5| <= 45 cm
        if (inDenominator)
        {
            sumW[0] += w;
            // fill the generated histograms here (mcPt, mcY, ..., weight w)
        }

        // -----------------------------------------------------------------------------
        // Reconstructed: the data cuts, in the order of the cut flow
        // -----------------------------------------------------------------------------
        bool passBoth = rcBoth == 1;                                               // both kaons have a reco track
        bool passSameVertex = rcSameVertex == 1;                                   // on one vertex
        bool passVertexMult = kpVtxNPrim == 2;                                     // that vertex has 2 primary tracks
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;        // exactly 2 primary tracks in the event
        bool passBbc = bbcEast == 0 && bbcWest == 0;                               // BBC veto
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;    // track quality
        bool passVz = std::abs(kpVz - vzCentre) <= vzHalfWidth;                    // reco |vz + 5| <= 45 cm
        bool passVr = std::hypot(kpVx, kpVy) <= vrMax;                             // reco vr <= 5 cm
        bool passY = std::abs(rcY) < pairYMax;                                     // pair rapidity
        bool passMass = rcMass > windowLow && rcMass < windowHigh;                 // phi mass window
        bool passPt = false;                                                       // pair pT
        if (wantedSample == 0) passPt = rcPt <= cohPairPtMax;
        if (wantedSample == 1) passPt = rcPt > incPairPtMin && rcPt < incPairPtMax;

        if (!passBoth) continue;
        sumW[1] += w;
        if (!passSameVertex) continue;
        sumW[2] += w;
        if (!passVertexMult) continue;
        sumW[3] += w;
        if (!passNPrim) continue;
        sumW[4] += w;
        if (!passBbc) continue;
        sumW[5] += w;
        if (!passHits) continue;
        sumW[6] += w;
        if (!passVz) continue;
        sumW[7] += w;
        if (!passVr) continue;
        sumW[8] += w;
        if (!passY) continue;
        sumW[9] += w;
        if (!passPt) continue;
        sumW[10] += w;
        hRCMass->Fill(rcMass,w);
        hRCTemplate->Fill(rcMass, w);

    }

    // ---------------------------------------------------------------------------------
    // Cut flow
    // ---------------------------------------------------------------------------------
    printf("%s MC (sample %d), sums of w\n", wantedSample == 0 ? "coherent" : "incoherent", wantedSample);
    printf("%-42s %14s %12s %12s\n", "cut", "sum w", "/ previous", "/ generated");
    for (int s = 0; s < nSteps; s++)
    {
        double toPrevious = s == 0 ? 1 : sumW[s] / sumW[s - 1];
        printf("%-42s %14.1f %12.4f %12.5f\n", stepName[s], sumW[s], toPrevious, sumW[s] / sumW[0]);
    }
    // ---------------------------------------------------------------------------------
    // Fit the RC mass distribution with a voigt
    // ---------------------------------------------------------------------------------
    double fitLow = 1., fitHigh = 1.04;
    double binWidth = hRCMass->GetBinWidth(1);
    TF1 *fVoigt = new TF1("fVoigt",
                          Form("[0] * %g * TMath::Voigt(x - [1], [2], [3])", binWidth),
                          fitLow, fitHigh);
    fVoigt->SetParNames("Yield", "Mean", "Sigma", "Gamma");
    fVoigt->SetParameters(hRCMass->Integral(), 1.01946, 0.0015, 0.004249);
    fVoigt->SetParLimits(1, fitLow, fitHigh);
    fVoigt->SetParLimits(2, 1e-4, 0.05);
    fVoigt->FixParameter(3, 0.004249); // PDG phi width (GeV/c^2); remove to float Gamma
    fVoigt->SetLineColor(kRed);
    hRCMass->Fit(fVoigt, "RQ0"); // R = use fit range, W = use weights, L = log likelihood, Q = quiet, 0 = no drawing
    printf("\nVoigt fit [%.2f, %.2f] GeV/c^2:\n", fitLow, fitHigh);
    printf("  Yield = %.1f +- %.1f\n", fVoigt->GetParameter(0), fVoigt->GetParError(0));
    printf("  Mean  = %.6f +- %.6f GeV/c^2\n", fVoigt->GetParameter(1), fVoigt->GetParError(1));
    printf("  Sigma = %.6f +- %.6f GeV/c^2\n", fVoigt->GetParameter(2), fVoigt->GetParError(2));
    printf("  Gamma = %.6f +- %.6f GeV/c^2\n", fVoigt->GetParameter(3), fVoigt->GetParError(3));
    printf("  chi2/ndf = %.1f / %d\n", fVoigt->GetChisquare(), fVoigt->GetNDF());
    TCanvas *cMass = new TCanvas("cMass", "", 800, 600);
    hRCMass->SetTitle(Form("%s MC (sample %d);m(K^{+}K^{-}) [GeV/c^{2}];weighted pairs / %.0f MeV/c^{2}",
                           wantedSample == 0 ? "coherent" : "incoherent", wantedSample, binWidth * 1e3));
    hRCMass->SetMarkerStyle(20);
    hRCMass->SetLineColor(kBlack);
    hRCMass->Draw("E");
    fVoigt->Draw("SAME");
    cMass->Print(Form("rc_mass_sample%d.pdf", wantedSample));

    // ---------------------------------------------------------------------------------
    // Fit the DATA mass spectrum with the RC template, and with the RC template + extra smearing
    // ---------------------------------------------------------------------------------
    // Signal = RC template (shape fixed, only the yield free), background = q^a e^{-bq}.
    // Extra smearing: the template is convolved with a Gaussian of width sigmaExtra, scanned from
    // 0 to 6 MeV. sigmaExtra = 0 is the plain RC template. If the data do not want sigmaExtra > 0,
    // the smearing of the MC is enough. No mass shift is applied to the template.

    // Data: pileup-weighted unlike-sign mass spectrum, all pairs of the skim.
    const char *sampleName = wantedSample == 0 ? "coherent" : "incoherent";
    TFile *dataFile = TFile::Open(Form("../../../data_analysis/hist_%s.root", sampleName));
    TH1D *dataMass = (TH1D *)dataFile->Get("uls_mass_all");
    dataBinWidth = dataMass->GetBinWidth(1);
    double dataFitMin = dataMass->GetXaxis()->GetXmin(), dataFitMax = dataMass->GetXaxis()->GetXmax();

    // Same fit as data_analysis/mass_fit_yield/yield_2d.C: weighted likelihood, bin integrals.
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    ROOT::Math::IntegratorOneDimOptions::SetDefaultIntegrator("Gauss"); // bin integrals of a histogram shape

    int nTemplateBins = hRCTemplate->GetNbinsX();
    double templateBinWidth = hRCTemplate->GetBinWidth(1);
    double fractionInWindow = hRCTemplate->Integral(hRCTemplate->FindBin(windowLow + 1e-6), hRCTemplate->FindBin(windowHigh - 1e-6)) /
                              hRCTemplate->Integral();

    const double scanStep = 0.25; // MeV
    double sigmaExtra[nScan];     // MeV
    double minus2LnL[nScan], yieldScan[nScan], yieldErrorScan[nScan];
    TF1 *fTemplate[nScan];
    double startYield = wantedSample == 0 ? 40 : 200;
    double startBkg[3] = {50, 1, 5}; // as the data fit

    for (int k = 0; k < nScan; k++)
    {
        sigmaExtra[k] = k * scanStep;
        double sigma = sigmaExtra[k] / 1000; // GeV/c^2

        // Template for this smearing.
        rcTemplate[k] = (TH1D *)hRCTemplate->Clone(Form("rc_template_%d", k));
        if (k > 0)
        {
            // Convolution with a Gaussian: the content of every bin i is spread over the bins j.
            rcTemplate[k]->Reset();
            for (int i = 1; i <= nTemplateBins; i++)
            {
                double content = hRCTemplate->GetBinContent(i);
                if (content == 0) continue;
                double centreI = hRCTemplate->GetBinCenter(i);
                double norm = 0;
                for (int j = 1; j <= nTemplateBins; j++) norm += TMath::Gaus(hRCTemplate->GetBinCenter(j), centreI, sigma);
                for (int j = 1; j <= nTemplateBins; j++)
                {
                    double share = TMath::Gaus(hRCTemplate->GetBinCenter(j), centreI, sigma) / norm;
                    rcTemplate[k]->AddBinContent(j, content * share);
                }
            }
        }
        rcTemplate[k]->Scale(1. / rcTemplate[k]->Integral() / templateBinWidth); // unit area, per GeV/c^2

        // Fit the data. Start from the previous fit.
        fTemplate[k] = new TF1(Form("f_template_%d", k), TemplatePlusBackground, dataFitMin, dataFitMax, 5);
        fTemplate[k]->SetParNames("Yield", "BkgNorm", "BkgPower", "BkgSlope", "Template");
        fTemplate[k]->SetParameters(startYield, startBkg[0], startBkg[1], startBkg[2], k);
        fTemplate[k]->FixParameter(4, k);
        // W: weighted likelihood, L: likelihood, S: return the result, R: fit range, Q: quiet, I: bin integral, 0: no drawing
        TFitResultPtr result = dataMass->Fit(fTemplate[k], "WLSRQI0");
        minus2LnL[k] = 2 * result->MinFcnValue();
        yieldScan[k] = fTemplate[k]->GetParameter(0);
        yieldErrorScan[k] = fTemplate[k]->GetParError(0);
        startYield = fTemplate[k]->GetParameter(0);
        startBkg[0] = fTemplate[k]->GetParameter(1);
        startBkg[1] = fTemplate[k]->GetParameter(2);
        startBkg[2] = fTemplate[k]->GetParameter(3);
    }

    // Best extra smearing, and where -2 ln L has risen by 1 above the minimum (about 1 sigma;
    // approximate, the data are weighted).
    int best = 0;
    for (int k = 0; k < nScan; k++)
        if (minus2LnL[k] < minus2LnL[best]) best = k;
    double upperLimit = -1; // MeV, -1 if not reached inside the scan
    for (int k = best + 1; k < nScan; k++)
    {
        if (minus2LnL[k] < minus2LnL[best] + 1) continue;
        // linear interpolation between the scan points k-1 and k
        upperLimit = sigmaExtra[k - 1] + scanStep * (minus2LnL[best] + 1 - minus2LnL[k - 1]) / (minus2LnL[k] - minus2LnL[k - 1]);
        break;
    }
    double lowerLimit = 0; // MeV, 0 if -2 ln L does not rise by 1 towards sigmaExtra = 0
    for (int k = best - 1; k >= 0; k--)
    {
        if (minus2LnL[k] < minus2LnL[best] + 1) continue;
        lowerLimit = sigmaExtra[k + 1] - scanStep * (minus2LnL[best] + 1 - minus2LnL[k + 1]) / (minus2LnL[k] - minus2LnL[k + 1]);
        break;
    }

    printf("\nFit of the %s DATA mass spectrum with the RC template (+ extra Gaussian smearing)\n", sampleName);
    printf("fraction of the RC template inside %.2f - %.2f: %.4f\n", windowLow, windowHigh, fractionInWindow);
    printf("%12s %10s %12s %20s\n", "sigmaExtra", "-2 ln L", "- minimum", "yield (all masses)");
    for (int k = 0; k < nScan; k++)
        printf("%8.2f MeV %10.2f %12.2f %12.1f +- %4.1f\n", sigmaExtra[k], minus2LnL[k], minus2LnL[k] - minus2LnL[best], yieldScan[k],
               yieldErrorScan[k]);
    printf("RC template, no extra smearing: -2 ln L = %.2f, yield = %.1f +- %.1f, in the mass window %.1f\n", minus2LnL[0], yieldScan[0],
           yieldErrorScan[0], yieldScan[0] * fractionInWindow);
    printf("best extra smearing: %.2f MeV, -2 ln L = %.2f (%.2f below no smearing)\n", sigmaExtra[best], minus2LnL[best],
           minus2LnL[0] - minus2LnL[best]);
    if (upperLimit >= 0) printf("-2 ln L rises by 1: from %.2f to %.2f MeV\n", lowerLimit, upperLimit);
    else printf("-2 ln L rises by 1: from %.2f MeV to beyond the scan (%.2f MeV)\n", lowerLimit, sigmaExtra[nScan - 1]);

    // Plot: data with the two fits (left), -2 ln L against the extra smearing (right).
    TCanvas *cTemplate = new TCanvas("cTemplate", "", 1300, 550);
    cTemplate->Divide(2, 1);

    cTemplate->cd(1);
    gPad->SetLeftMargin(0.12);
    dataMass->SetStats(0);
    dataMass->SetTitle(Form("%s data, RC template + q^{a}e^{-bq};m(K^{+}K^{-}) [GeV/c^{2}];weighted pairs / %.1f MeV/c^{2}", sampleName,
                            dataBinWidth * 1e3));
    dataMass->SetMarkerStyle(20);
    dataMass->SetMarkerSize(0.7);
    dataMass->SetLineColor(kBlack);
    dataMass->GetXaxis()->SetRangeUser(dataFitMin, 1.08);
    dataMass->SetMaximum(1.6 * dataMass->GetMaximum());
    dataMass->Draw("E");
    fTemplate[0]->SetLineColor(kBlue);
    fTemplate[0]->SetNpx(1000);
    fTemplate[0]->Draw("SAME");
    if (best > 0) // the data prefer some extra smearing: draw that fit too
    {
        fTemplate[best]->SetLineColor(kRed);
        fTemplate[best]->SetLineStyle(2);
        fTemplate[best]->SetNpx(1000);
        fTemplate[best]->Draw("SAME");
    }
    TLegend *legend = new TLegend(0.36, 0.70, 0.89, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(dataMass, "data, pileup weighted", "lp");
    legend->AddEntry(fTemplate[0], Form("RC template: -2lnL = %.1f", minus2LnL[0]), "l");
    if (best > 0)
        legend->AddEntry(fTemplate[best], Form("RC #otimes Gauss(%.2f MeV): -2lnL = %.1f", sigmaExtra[best], minus2LnL[best]), "l");
    legend->Draw();

    cTemplate->cd(2);
    gPad->SetLeftMargin(0.12);
    double deltaLnL[nScan];
    for (int k = 0; k < nScan; k++) deltaLnL[k] = minus2LnL[k] - minus2LnL[best];
    TGraph *scan = new TGraph(nScan, sigmaExtra, deltaLnL);
    scan->SetTitle(Form("%s: scan of the extra smearing;extra Gaussian smearing #sigma_{extra} [MeV/c^{2}];-2 ln L - minimum", sampleName));
    scan->SetMarkerStyle(20);
    scan->SetMarkerSize(0.7);
    scan->Draw("ALP");
    TLine *oneLine = new TLine(sigmaExtra[0], 1, sigmaExtra[nScan - 1], 1);
    oneLine->SetLineStyle(2);
    oneLine->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);
    text.DrawLatex(0.16, 0.84, Form("best: %.2f MeV", sigmaExtra[best]));
    if (upperLimit >= 0) text.DrawLatex(0.16, 0.79, Form("#Delta = 1: %.2f to %.2f MeV", lowerLimit, upperLimit));
    else text.DrawLatex(0.16, 0.79, Form("#Delta = 1: %.2f to > %.2f MeV", lowerLimit, sigmaExtra[nScan - 1]));

    cTemplate->Print(Form("rc_template_fit_sample%d.pdf", wantedSample));
}
