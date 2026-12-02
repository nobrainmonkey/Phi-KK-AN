// Run from plots/events/pile_up/weights/closure/ after ../pileup_weight.C(100):
//     root -l -b -q phi_vz_closure.C
//
// Closure of the pileup weight on the phi candidates: after the weight, the vz of the phi
// pairs should follow the in-time luminous region (measured with TOF-matched di-pions),
// inside the nominal window AND in the tails out to |vz| <= 100 cm.
//
// For every phi pair in the mass window with |vz| <= 100 cm:
//     w = 1                                    crossing / opposite-half pair (in time)
//     w = w_same_half(|vz + 5|)                same-half pair
// with w_same_half from ../pileup_weight_vz100.root (identical to the nominal vz45 file
// inside |vz + 5| <= 45 cm).
//
// Plot (coherent on top, incoherent below):
//   left:  unweighted pairs          right: weighted pairs
//   red:   luminous region  f(vz) = N [(1 - w2) G(mu1, sigma1) + w2 G(mu2, sigma2)],
//          N = (weighted pairs inside the window) / (fraction of f inside the window).
//          The same curve on both sides. It is not fitted.
// No background subtraction. Output: phi_vz_closure.pdf
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>

// In-time luminous region from TOF-matched di-pions (plots/events/vz_pion.C, ULS - LS, no Vr cut).
const double lumMu1 = -5.45, lumSigma1 = 18.47; // cm, narrow Gaussian
const double lumMu2 = -2.95, lumSigma2 = 32.4;  // cm, wide Gaussian
const double lumW2 = 0.169;                     // area fraction of the wide Gaussian

// Gaussian normalized to unit area.
double Gaussian(double z, double mean, double sigma)
{
    double u = (z - mean) / sigma;
    return std::exp(-0.5 * u * u) / (sigma * std::sqrt(2 * TMath::Pi()));
}

// Luminous region, unit area.
double LuminousRegion(double z)
{
    return (1 - lumW2) * Gaussian(z, lumMu1, lumSigma1) + lumW2 * Gaussian(z, lumMu2, lumSigma2);
}

// Integral of the luminous region from zLow to zHigh (sum of 0.01 cm steps).
double LuminousRegionIntegral(double zLow, double zHigh)
{
    double sum = 0;
    double step = 0.01;
    for (double z = zLow + step / 2; z < zHigh; z += step) sum += LuminousRegion(z) * step;
    return sum;
}

void phi_vz_closure(TString input_file = "../../../../../data/phi-kk-mudst.root")
{
    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    const double vzMax = 100, vrMax = 5;           // cm
    const double windowLow = -50, windowHigh = 40; // cm, the nominal window |vz + 5| <= 45
    const char *sampleName[2] = {"Coherent", "Incoherent"};

    // Pileup weight (same-half pairs) out to |vz| <= 100 cm.
    TFile weightFile("../pileup_weight_vz100.root");
    TH1D *wSameHalf = (TH1D *)weightFile.Get("w_same_half");

    // Kaon PID calibration: mean nSigmaKaon versus momentum, subtracted before the chi2 cut.
    TFile *calibrationFile = TFile::Open("../../../../track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *nSigmaKaonShift = (TH1D *)calibrationFile->Get("hMeanNSigmaKaon");
    double shiftPMin = nSigmaKaonShift->GetBinCenter(1);
    double shiftPMax = nSigmaKaonShift->GetBinCenter(nSigmaKaonShift->GetNbinsX());

    // ---------------------------------------------------------------------------------
    // Tree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(input_file);
    TTree *tree = (TTree *)file->Get("uls_data");
    Double_t vx, vy, vz, mass, pairPt, pairY, pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2, chi2Pion;
    UShort_t bbcEast, bbcWest, nHits1, nHits2, nCrossCm, nWestOnly, nEastOnly;
    UInt_t nPrimary;
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_event_vx", &vx);
    tree->SetBranchAddress("uls_pair_event_vy", &vy);
    tree->SetBranchAddress("uls_pair_event_vz", &vz);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nSigmaKaon1);
    tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nSigmaKaon2);
    tree->SetBranchAddress("uls_phi_x2pipi", &chi2Pion);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    // Histograms: 10 cm bins; the window edges -50 and 40 cm are bin edges.
    // sample 0 = coherent, 1 = incoherent.
    TH1D *unweighted[2], *weighted[2];
    for (int sample = 0; sample < 2; sample++)
    {
        unweighted[sample] = new TH1D(Form("unweighted_%d", sample), ";V_{z} [cm];pairs / 10 cm", 20, -100, 100);
        weighted[sample] = new TH1D(Form("weighted_%d", sample), ";V_{z} [cm];weighted pairs / 10 cm", 20, -100, 100);
        unweighted[sample]->Sumw2();
        weighted[sample]->Sumw2();
    }

    // ---------------------------------------------------------------------------------
    // Loop over the phi candidates
    // ---------------------------------------------------------------------------------
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);

        // Event and track selection.
        if (bbcEast != 0 || bbcWest != 0) continue;         // BBC veto
        if (nPrimary != 2) continue;                        // exactly two primary tracks
        if (nHits1 < 20 || nHits2 < 20) continue;           // track quality
        if (std::hypot(vx, vy) > vrMax) continue;           // transverse vertex
        if (std::abs(vz) > vzMax) continue;                 // |vz| <= 100 cm
        if (std::abs(pairY) >= 0.5) continue;               // pair rapidity
        if (mass <= 1.00 || mass >= 1.04) continue;         // phi mass window

        // Kaon PID: chi2 of the two shifted nSigmaKaon values.
        double p1 = pt1 * std::cosh(eta1);
        double p2 = pt2 * std::cosh(eta2);
        if (p1 < shiftPMin) p1 = shiftPMin;
        if (p1 > shiftPMax) p1 = shiftPMax;
        if (p2 < shiftPMin) p2 = shiftPMin;
        if (p2 > shiftPMax) p2 = shiftPMax;
        double corrected1 = nSigmaKaon1 - nSigmaKaonShift->Interpolate(p1);
        double corrected2 = nSigmaKaon2 - nSigmaKaonShift->Interpolate(p2);
        double chi2Kaon = corrected1 * corrected1 + corrected2 * corrected2;

        // Coherent or incoherent selection.
        int sample = -1;
        if (pairPt <= 0.1 && chi2Kaon <= 15 && pt1 <= 0.2 && pt2 <= 0.2) sample = 0;
        if (pairPt > 0.3 && pairPt < 0.9 && chi2Kaon <= 10 && chi2Pion >= 15) sample = 1;
        if (sample < 0) continue;

        // Pileup weight.
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        double w = 1;
        if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz + 5)));

        unweighted[sample]->Fill(vz);
        weighted[sample]->Fill(vz, w);
    }

    // ---------------------------------------------------------------------------------
    // Compare with the luminous region
    // ---------------------------------------------------------------------------------
    double lumInWindow = LuminousRegionIntegral(windowLow, windowHigh); // 0.960
    double lumOutside = LuminousRegionIntegral(-100, windowLow) + LuminousRegionIntegral(windowHigh, 100);
    int firstWindowBin = unweighted[0]->FindBin(windowLow + 1);
    int lastWindowBin = unweighted[0]->FindBin(windowHigh - 1);
    int nBins = unweighted[0]->GetNbinsX();

    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 1100);
    canvas->Divide(2, 2);
    TLatex text;
    text.SetNDC();

    for (int sample = 0; sample < 2; sample++)
    {
        // Sums inside and outside the window.
        double rawIn = 0, rawOut = 0, weightedIn = 0, weightedOut = 0, weightedOutErr2 = 0;
        for (int b = 1; b <= nBins; b++)
        {
            bool inWindow = (b >= firstWindowBin && b <= lastWindowBin);
            if (inWindow)
            {
                rawIn += unweighted[sample]->GetBinContent(b);
                weightedIn += weighted[sample]->GetBinContent(b);
            }
            else
            {
                rawOut += unweighted[sample]->GetBinContent(b);
                weightedOut += weighted[sample]->GetBinContent(b);
                weightedOutErr2 += weighted[sample]->GetBinError(b) * weighted[sample]->GetBinError(b);
            }
        }

        // Luminous region scaled to the weighted pairs inside the window.
        double norm = weightedIn / lumInWindow;
        double expectedOut = norm * lumOutside;
        TH1D *curve = new TH1D(Form("curve_%d", sample), "", 400, -100, 100); // drawn as a smooth line
        for (int b = 1; b <= curve->GetNbinsX(); b++)
            curve->SetBinContent(b, norm * 10 * LuminousRegion(curve->GetBinCenter(b))); // per 10 cm bin
        curve->SetLineColor(kRed);
        curve->SetLineWidth(2);

        // chi2 inside the window against the curve, with the data errors.
        // Weighted: ndf = 9 bins - 1 (N is fixed by the weighted sum). Unweighted: ndf = 9.
        double chi2Weighted = 0, chi2Unweighted = 0;
        for (int b = firstWindowBin; b <= lastWindowBin; b++)
        {
            double binLow = weighted[sample]->GetBinLowEdge(b);
            double expected = norm * LuminousRegionIntegral(binLow, binLow + 10);
            double errWeighted = weighted[sample]->GetBinError(b);
            double errUnweighted = unweighted[sample]->GetBinError(b);
            if (errWeighted > 0) chi2Weighted += std::pow(weighted[sample]->GetBinContent(b) - expected, 2) / (errWeighted * errWeighted);
            if (errUnweighted > 0) chi2Unweighted += std::pow(unweighted[sample]->GetBinContent(b) - expected, 2) / (errUnweighted * errUnweighted);
        }
        int nWindowBins = lastWindowBin - firstWindowBin + 1;

        printf("%s: unweighted %.0f in window, %.0f outside; weighted %.1f in window, %.1f +- %.1f outside; luminous region expects %.1f outside\n",
               sampleName[sample], rawIn, rawOut, weightedIn, weightedOut, std::sqrt(weightedOutErr2), expectedOut);
        printf("%s: chi2/ndf in window: unweighted %.1f/%d, weighted %.1f/%d\n", sampleName[sample], chi2Unweighted, nWindowBins,
               chi2Weighted, nWindowBins - 1);

        // Same y scale on both pads.
        double yMax = 1.6 * std::max(unweighted[sample]->GetMaximum(), curve->GetMaximum());
        const char *selection = sample == 0 ? "p_{T} #leq 0.1 GeV/c, track p_{T} #leq 0.2 GeV/c, #chi^{2}_{KK} #leq 15, |y| < 0.5"
                                            : "0.3 < p_{T} < 0.9 GeV/c, #chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15, |y| < 0.5";

        for (int side = 0; side < 2; side++) // 0 = unweighted, 1 = weighted
        {
            canvas->cd(2 * sample + side + 1);
            gPad->SetTopMargin(0.15);
            gPad->SetRightMargin(0.04);
            TH1D *h = side == 0 ? unweighted[sample] : weighted[sample];
            h->SetMinimum(0);
            h->SetMaximum(yMax);
            h->SetMarkerStyle(20);
            h->SetLineColor(kBlack);
            h->GetYaxis()->SetTitleOffset(1.2);
            h->Draw("E");
            curve->Draw("HIST L SAME");
            for (double x : {windowLow, windowHigh})
            {
                TLine *line = new TLine(x, 0, x, 0.60 * yMax);
                line->SetLineStyle(2);
                line->SetLineColor(kGray + 2);
                line->Draw();
            }

            TLegend *legend = new TLegend(0.12, 0.64, 0.60, 0.84);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextSize(0.033);
            if (side == 0)
            {
                legend->SetHeader(Form("%s #phi, unweighted", sampleName[sample]));
                legend->AddEntry(h, Form("pairs: %.0f in window, %.0f outside", rawIn, rawOut), "lp");
                legend->AddEntry(curve, Form("luminous region: %.1f outside", expectedOut), "l");
                legend->AddEntry((TObject *)0, Form("#chi^{2}/ndf in window = %.1f/%d", chi2Unweighted, nWindowBins), "");
            }
            else
            {
                legend->SetHeader(Form("%s #phi, pileup weighted", sampleName[sample]));
                legend->AddEntry(h, Form("#Sigma w: %.1f in window, %.1f #pm %.1f outside", weightedIn, weightedOut, std::sqrt(weightedOutErr2)), "lp");
                legend->AddEntry(curve, Form("luminous region: %.1f outside", expectedOut), "l");
                legend->AddEntry((TObject *)0, Form("#chi^{2}/ndf in window = %.1f/%d", chi2Weighted, nWindowBins - 1), "");
            }
            legend->Draw();

            text.SetTextSize(0.033);
            text.SetTextColor(kBlack);
            text.DrawLatex(0.10, 0.95, selection);
            text.DrawLatex(0.10, 0.905, "1.00 < M_{KK} < 1.04 GeV/c^{2}, |V_{z}| #leq 100 cm, no bkg subtraction");

            // Equation of the red curve, once.
            if (sample == 0 && side == 1)
            {
                text.SetTextSize(0.030);
                text.SetTextColor(kRed + 1);
                text.DrawLatex(0.63, 0.81, "f(V_{z}) = N [(1-w_{2}) G_{1} + w_{2} G_{2}]");
                text.DrawLatex(0.63, 0.77, "G_{i}: unit-area Gaussian (#mu_{i}, #sigma_{i})");
                text.DrawLatex(0.63, 0.73, Form("#mu_{1} = %.2f, #sigma_{1} = %.2f cm", lumMu1, lumSigma1));
                text.DrawLatex(0.63, 0.69, Form("#mu_{2} = %.2f, #sigma_{2} = %.1f cm", lumMu2, lumSigma2));
                text.DrawLatex(0.63, 0.65, Form("w_{2} = %.3f (TOF di-pions)", lumW2));
                text.DrawLatex(0.63, 0.61, Form("N = #Sigma w (window) / %.3f", lumInWindow));
            }
        }
    }
    canvas->Print("phi_vz_closure.pdf");
}
