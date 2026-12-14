// Run from results/intermediate/:   root -l -b -q 'step02_nsigma_kaon_shift.C("nominal")'
//
// STEP 2. Kaon PID calibration: mean nSigmaKaon versus momentum for TOF-identified kaons.
// The mean is the shift that is subtracted from nSigmaKaon before chi2_KK is made (step 4).
// This step does not use the phi cuts: it gives the same result for every variation.
//
// Reads
//   inputKaonTof      tree KaonTree, one entry per event, the track branches are vectors:
//                     track_pt, track_eta, track_nSigmaKaon, track_m2
//                     (peripheral Au+Au, TOF-matched primary tracks, 0.22 < m^2 < 0.28 GeV^2/c^4
//                     already applied in the production)
// Writes
//   output/<variation>/nsigma_kaon_shift/nsigma_kaon_shift.root
//       hMeanNSigmaKaon      mean nSigmaKaon per momentum bin (the calibration)
//       gMeanNSigmaKaon      the same as a graph
//       hNSigma_pbin_<b>     nSigmaKaon distribution of every momentum bin
//   output/<variation>/nsigma_kaon_shift/nsigma_kaon_shift.pdf      mean versus momentum
//   output/<variation>/nsigma_kaon_shift/fits/nsigmakaon_fit_pbin_<b>.pdf   fit of every bin
//   output/<variation>/nsigma_kaon_shift/nsigma_kaon_shift.txt      the numbers
//
// Method (copied from plots/track/kaon_tof.C):
//   tracks with |nSigmaKaon| < 5 and 0.22 < m^2 < 0.27 GeV^2/c^4;
//   momentum bins 0.1 - 2.5 GeV/c in steps of 0.1 GeV/c, p = pT cosh(eta);
//   in each bin the nSigmaKaon distribution (120 bins, -6 to 6) is fitted with a Gaussian in
//   [-5, 5] if it has more than 30 entries; otherwise the histogram mean is used.
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLine.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include "cuts.h"
#include "inputs.h"
#include "PlotStyle.h"

void step02_nsigma_kaon_shift(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "nsigma_kaon_shift");

    // ---------------------------------------------------------------------------------
    // Input: the TOF kaon tree
    // ---------------------------------------------------------------------------------
    TFile *inputFile = TFile::Open(inputKaonTof, "READ");
    TTree *tree = inputFile ? inputFile->Get<TTree>("KaonTree") : nullptr;
    if (!tree || !tree->GetEntries()) throw std::runtime_error("Missing or empty KaonTree");

    // One entry per event; the track branches are vectors.
    std::vector<double> *trackPt = nullptr;
    std::vector<double> *trackEta = nullptr;
    std::vector<double> *trackNSigmaKaon = nullptr;
    std::vector<double> *trackM2 = nullptr;
    tree->SetBranchStatus("*", false);
    tree->SetBranchStatus("track_pt", true);
    tree->SetBranchStatus("track_eta", true);
    tree->SetBranchStatus("track_nSigmaKaon", true);
    tree->SetBranchStatus("track_m2", true);
    tree->SetBranchAddress("track_pt", &trackPt);
    tree->SetBranchAddress("track_eta", &trackEta);
    tree->SetBranchAddress("track_nSigmaKaon", &trackNSigmaKaon);
    tree->SetBranchAddress("track_m2", &trackM2);

    // ---------------------------------------------------------------------------------
    // Momentum bins: 0.1 - 2.5 GeV/c in steps of 0.1 (edges written out)
    // ---------------------------------------------------------------------------------
    const int nP = 24;
    const double pBins[nP + 1] = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3,
                                  1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5};
    const double pMin = pBins[0], pMax = pBins[nP];

    // nSigmaKaon distribution of every momentum bin.
    TH1D *hNSigma[nP];
    for (int b = 0; b < nP; b++)
    {
        hNSigma[b] = new TH1D(Form("hNSigma_pbin_%d", b),
                              Form("nSigmaKaon, %.2f < p < %.2f;n#sigma_{K};Tracks", pBins[b], pBins[b + 1]),
                              120, -6, 6);
        hNSigma[b]->Sumw2();
    }

    // ---------------------------------------------------------------------------------
    // Loop over the events and their tracks
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        for (size_t j = 0; j < trackPt->size(); j++)
        {
            // Track cuts.
            double nSigmaKaon = (*trackNSigmaKaon)[j];
            double m2 = (*trackM2)[j];
            if (std::abs(nSigmaKaon) >= 5) continue;
            if (m2 <= 0.22 || m2 >= 0.27) continue;

            // Fill the momentum bin of the track.
            double p = (*trackPt)[j] * std::cosh((*trackEta)[j]);
            for (int b = 0; b < nP; b++)
            {
                if (p >= pBins[b] && p < pBins[b + 1])
                {
                    hNSigma[b]->Fill(nSigmaKaon);
                    break;
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Mean nSigmaKaon of every bin: Gaussian fit, or the histogram mean if 30 entries or fewer
    // ---------------------------------------------------------------------------------
    TGraphErrors *gMean = new TGraphErrors(nP);
    gMean->SetName("gMeanNSigmaKaon");
    gMean->SetTitle("Mean nSigmaKaon vs p;p (GeV/c);<nSigmaKaon>");
    TH1D *hMean = new TH1D("hMeanNSigmaKaon", "", nP, pBins);

    FILE *summary = fopen(outDir + "nsigma_kaon_shift.txt", "w");
    fprintf(summary, "# Mean nSigmaKaon versus momentum, TOF-identified kaons (%s)\n", inputKaonTof);
    fprintf(summary, "# |nSigmaKaon| < 5, 0.22 < m^2 < 0.27 GeV^2/c^4; Gaussian fit in [-5, 5], histogram mean if <= 30 entries\n");
    fprintf(summary, "# p_low p_high [GeV/c]   mean   error   tracks   method\n");

    TF1 *fits[nP];
    for (int b = 0; b < nP; b++)
    {
        fits[b] = nullptr;
        double mean, err;
        if (hNSigma[b]->GetEntries() > 30)
        {
            fits[b] = new TF1(Form("gaus_%d", b), "gaus", -5, 5);
            hNSigma[b]->Fit(fits[b], "Q0");
            mean = fits[b]->GetParameter(1);
            err = fits[b]->GetParError(1);
        }
        else
        {
            mean = hNSigma[b]->GetMean();
            err = hNSigma[b]->GetMeanError();
        }
        double pCentre = hMean->GetBinCenter(b + 1);
        gMean->SetPoint(b, pCentre, mean);
        gMean->SetPointError(b, 0.5 * hMean->GetBinWidth(b + 1), err);
        hMean->SetBinContent(b + 1, mean);
        hMean->SetBinError(b + 1, err);
        printf("p [%.1f, %.1f): <nSigmaKaon> = %6.3f +/- %.3f  (%.0f tracks)\n",
               pBins[b], pBins[b + 1], mean, err, hNSigma[b]->GetEntries());
        fprintf(summary, "%.1f %.1f  %9.6f  %.6f  %.0f  %s\n", pBins[b], pBins[b + 1], mean, err, hNSigma[b]->GetEntries(),
                fits[b] ? "fit" : "mean");
    }
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "nsigma_kaon_shift.root", "RECREATE");
    gMean->Write();
    hMean->Write();
    for (int b = 0; b < nP; b++) hNSigma[b]->Write();
    outFile->Close();

    // ---------------------------------------------------------------------------------
    // Plot: mean nSigmaKaon versus momentum
    // ---------------------------------------------------------------------------------
    PlotStyle::Options opt;
    opt.title = "Au+Au, Run 19";
    opt.subtitle = "#sqrt{s_{NN}} = 200 GeV";
    opt.note = "70-80%, TOF kaons";
    opt.xlabel = "p [GeV/c]";
    opt.ylabel = "#LTn#sigma_{K}#GT";
    opt.showLegend = false;
    opt.showEntries = false;
    opt.YRange(-0.5, 2.5);
    TCanvas *c = PlotStyle::Draw({{hMean, "", "E1", kBlack}}, opt);
    TLine zero(pMin, 0, pMax, 0);
    zero.SetLineStyle(2);
    zero.SetLineColor(kGray + 2);
    zero.Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.032);
    t.SetTextAlign(31);
    t.DrawLatex(0.93, 0.20, "|n#sigma_{K}| < 5, 0.22 < m^{2} < 0.27 GeV^{2}/c^{4}");
    c->Print(outDir + "nsigma_kaon_shift.pdf");

    // ---------------------------------------------------------------------------------
    // Plots: the Gaussian fit of every momentum bin, fits/nsigmakaon_fit_pbin_<b>.pdf
    // ---------------------------------------------------------------------------------
    gSystem->mkdir(outDir + "fits", true);
    for (int b = 0; b < nP; b++)
    {
        PlotStyle::Options o;
        o.title = Form("%.1f < p < %.1f GeV/c", pBins[b], pBins[b + 1]);
        o.xlabel = "n#sigma_{K}";
        o.ylabel = "Tracks";
        o.showLegend = false;
        o.labelSize = 0.05;
        o.titleSize = 0.058;
        o.left = 0.17;
        o.yTitleOffset = 1.35;
        o.annotationX = 0.21;
        if (fits[b])
        {
            o.subtitle = Form("#mu = %.3f #pm %.3f", fits[b]->GetParameter(1), fits[b]->GetParError(1));
            o.note = Form("#sigma = %.3f", fits[b]->GetParameter(2));
        }
        else
        {
            o.subtitle = Form("mean = %.3f (no fit)", hNSigma[b]->GetMean());
        }
        TCanvas *cb = PlotStyle::Draw({{hNSigma[b], "", "E1", kBlack}}, o);
        if (fits[b])
        {
            fits[b]->SetLineColor(kRed + 1);
            fits[b]->SetLineWidth(2);
            fits[b]->SetNpx(400);
            fits[b]->Draw("SAME");
        }
        cb->Print(outDir + Form("fits/nsigmakaon_fit_pbin_%02d.pdf", b));
    }
}
