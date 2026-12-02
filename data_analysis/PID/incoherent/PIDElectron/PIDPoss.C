// Run from data_analysis/PID/incoherent/PIDElectron/:
//     root -l -b -q PIDPoss.C
//
// PID efficiency from TOF-identified kaons ("donors"), WITH ELECTRON REJECTION.
// Same as ../PIDPoss.C, plus the electron requirements
//     chi2_ee >= 10 and chi2_ee >= 2 * chi2_KK (corrected)
// in the pass condition. Everything of this version stays in this folder.
//
// Step 1 (this file so far): read the TOF kaons and sort them into boxes by momentum
// (K+ and K- together: their dE/dx response is the same). Each donor keeps its own dE/dx
// response together:
//     corrected nSigmaKaon, nSigmaPion, nSigmaElectron.
// The TOF sample contains wrongly matched non-kaons (flat in p, about 1100 per 10 MeV/c),
// mostly pions. Two cuts remove them where they cannot be confused with a kaon:
//   p < 0.50 GeV/c: |nSigmaPion| < 3. A real kaon is more than 8 sigma above the pion band.
//   p < 0.35 GeV/c: corrected nSigmaKaon < -6. Everything else far below the kaon band
//                   (electrons too); the region between -12 and -3 sigma is empty.
// Above 0.5 GeV/c the bands approach and no cut is made.
// Output: plots/donors_per_box.pdf/.png, the number of donors in each box.

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include <TH2D.h>
#include <iostream>
#include "TRandom3.h"

void PIDPoss()
{
    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    const char *kaonFileName = "../../../../data/kaon_mudst_an.root";                     // TOF kaons, 60-80%
    const char *shiftFileName = "../../../../plots/track/PID/nsigmakaon_mean_vs_p.root"; // nSigmaKaon shift

    const double m2Min = 0.22, m2Max = 0.28; // GeV^2/c^4, TOF kaon mass window
    const int nHitsMin = 20;                 // same track-quality cut as the analysis

    // Pion rejection at low momentum, where the pion band is far from the kaon band
    // Rejection of non-kaons at low momentum
    const double pionCutPMax = 0.5;      // GeV/c, the pion cut is applied below this momentum
    const double pionCutNSigmaPi = 3.0;  // donors with |nSigmaPion| below this are removed
    const double lowCutPMax = 0.35;      // GeV/c, the low-side cut is applied below this momentum
    const double lowCutNSigmaK = -6.0;   // donors with corrected nSigmaKaon below this are removed

    // Momentum boxes: 0 - 1 GeV/c in 10 MeV/c steps.
    const int nPBins = 100;
    const double pMax = 1.0;
    const double pBinWidth = pMax / nPBins;

    // ---------------------------------------------------------------------------------
    // nSigmaKaon shift <nSigmaKaon>(p), measured with the same TOF kaons (note sec. 4.2.1)
    // ---------------------------------------------------------------------------------
    TFile *shiftFile = TFile::Open(shiftFileName);
    TH1D *shiftHist = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    // Interpolate() is only defined between the first and the last bin centre.
    double shiftPMin = shiftHist->GetBinCenter(1);
    double shiftPMax = shiftHist->GetBinCenter(shiftHist->GetNbinsX());

    // cuts
    double chisqKKMax = 10;
    double chisqPiPiMin = 15;
    double chisqEEMin = 10;   // electron rejection: chi2_ee >= chisqEEMin ...
    double chisqEEFactor = 2; // ... and chi2_ee >= chisqEEFactor * chi2_KK
    int nDraws = 10000;
    int nMinDonors = 30;

    // ---------------------------------------------------------------------------------
    // Kaon tree: one entry per event, the track branches are vectors
    // ---------------------------------------------------------------------------------
    TFile *kaonFile = TFile::Open(kaonFileName);
    TTree *kaonTree = (TTree *)kaonFile->Get("KaonTree");

    std::vector<double> *trackPt = 0, *trackEta = 0, *trackM2 = 0;
    std::vector<double> *trackNSigmaKaon = 0, *trackNSigmaPion = 0, *trackNSigmaElectron = 0;
    std::vector<short> *trackCharge = 0;
    std::vector<unsigned short> *trackNHits = 0;

    kaonTree->SetBranchStatus("*", 0);
    for (const char *br : {"track_pt", "track_eta", "track_m2", "track_nSigmaKaon", "track_nSigmaPion", "track_nSigmaElectron",
                           "track_charge", "track_nHits"})
        kaonTree->SetBranchStatus(br, 1);

    kaonTree->SetBranchAddress("track_pt", &trackPt);
    kaonTree->SetBranchAddress("track_eta", &trackEta);
    kaonTree->SetBranchAddress("track_m2", &trackM2);
    kaonTree->SetBranchAddress("track_nSigmaKaon", &trackNSigmaKaon);
    kaonTree->SetBranchAddress("track_nSigmaPion", &trackNSigmaPion);
    kaonTree->SetBranchAddress("track_nSigmaElectron", &trackNSigmaElectron);
    kaonTree->SetBranchAddress("track_charge", &trackCharge);
    kaonTree->SetBranchAddress("track_nHits", &trackNHits);

    // ---------------------------------------------------------------------------------
    // The boxes. The same index in the two vectors of a box is the SAME donor track.
    // Tracks without dE/dx (nSigma = -999) stay in: they are kaons that fail the PID.
    // ---------------------------------------------------------------------------------
    static std::vector<float> boxCorrK[nPBins]; // nSigmaKaon - shift(p)
    static std::vector<float> boxPi[nPBins];    // nSigmaPion
    static std::vector<float> boxE[nPBins];     // nSigmaElectron

    // Removed pions per momentum bin, only to show them on the plot
    TH1D *removedHist = new TH1D("removedHist", ";p [GeV/c];Tracks / 10 MeV/c", nPBins, 0, pMax);

    long nDonors = 0;
    long nRemoved = 0;
    Long64_t nEvents = kaonTree->GetEntries();
    for (Long64_t event = 0; event < nEvents; event++)
    {
        kaonTree->GetEntry(event);

        for (unsigned int i = 0; i < trackPt->size(); i++)
        {
            // Donor selection: TOF kaon mass, track quality, momentum range. No dE/dx cut.
            if ((*trackM2)[i] <= m2Min || (*trackM2)[i] >= m2Max) continue;
            if ((*trackNHits)[i] < nHitsMin) continue;
            double p = (*trackPt)[i] * std::cosh((*trackEta)[i]);
            if (p >= pMax) continue;

            // Corrected nSigmaKaon
            double shiftP = p;
            if (shiftP < shiftPMin) shiftP = shiftPMin;
            if (shiftP > shiftPMax) shiftP = shiftPMax;
            double corrK = (*trackNSigmaKaon)[i] - shiftHist->Interpolate(shiftP);

            // Pion rejection. Tracks without dE/dx (-999) are not pions: keep them.
            bool hasDedx = (*trackNSigmaKaon)[i] > -900;
            bool isPion = p < pionCutPMax && std::abs((*trackNSigmaPion)[i]) < pionCutNSigmaPi;
            bool isFarBelow = p < lowCutPMax && corrK < lowCutNSigmaK;
            if (hasDedx && (isPion || isFarBelow))
            {
                removedHist->Fill(p);
                nRemoved++;
                continue;
            }

            // Which box
            int pBin = int(p / pBinWidth); // e.g. p = 0.437 GeV/c -> bin 43 (0.43 - 0.44)

            boxCorrK[pBin].push_back(corrK);
            boxPi[pBin].push_back((*trackNSigmaPion)[i]);
            boxE[pBin].push_back((*trackNSigmaElectron)[i]);
            nDonors++;
        }
    }
    printf("TOF kaon donors: %ld (removed as non-kaons: %ld)\n", nDonors, nRemoved);

    // ---------------------------------------------------------------------------------
    // Drawing process: for each pair of momentum boxes (p1, p2), draw one donor per kaon
    // nDraws times and count how often the pair passes the PID cuts.
    // ---------------------------------------------------------------------------------
    TH2D *hTrackDrawPass = new TH2D("hTrackDrawPass", ";p_{1} [GeV/c];p_{2} [GeV/c];Draws passing PID", nPBins, 0, pMax, nPBins, 0, pMax);
    TH2D *hTrackDrawAll = new TH2D("hTrackDrawAll", ";p_{1} [GeV/c];p_{2} [GeV/c];Draws", nPBins, 0, pMax, nPBins, 0, pMax);
    hTrackDrawPass->Sumw2();
    hTrackDrawAll->Sumw2();

    TRandom3 rng(12345); // fixed seed: the map is the same every time the macro runs

    // Boxes with too few donors are not used (printed once here, not for every cell)
    printf("\nBoxes with fewer than %d donors (not used):", nMinDonors);
    for (int ip = 0; ip < nPBins; ip++)
    {
        if ((int)boxCorrK[ip].size() < nMinDonors) printf(" %d", ip);
    }
    printf("\n");

    for (int ip = 0; ip < nPBins; ip++)
    {
        if ((int)boxCorrK[ip].size() < nMinDonors) continue;

        for (int jp = ip; jp < nPBins; jp++)
        {
            if ((int)boxCorrK[jp].size() < nMinDonors) continue;

            double p1 = (ip + 0.5) * pBinWidth;
            double p2 = (jp + 0.5) * pBinWidth;

            for (int draw = 0; draw < nDraws; draw++)
            {
                // one donor per kaon: the SAME index gives its nSigmaKaon, nSigmaPion and nSigmaElectron
                int donor1 = rng.Integer(boxCorrK[ip].size());
                int donor2 = rng.Integer(boxCorrK[jp].size());
                double corrK1 = boxCorrK[ip][donor1];
                double corrK2 = boxCorrK[jp][donor2];
                double corrPi1 = boxPi[ip][donor1];
                double corrPi2 = boxPi[jp][donor2];
                double e1 = boxE[ip][donor1];
                double e2 = boxE[jp][donor2];

                double chisqKK = corrK1 * corrK1 + corrK2 * corrK2;
                double chisqPiPi = corrPi1 * corrPi1 + corrPi2 * corrPi2;
                double chisqEE = e1 * e1 + e2 * e2;
                bool passElectron = chisqEE >= chisqEEMin && chisqEE >= chisqEEFactor * chisqKK;
                bool pass = chisqKK <= chisqKKMax && chisqPiPi >= chisqPiPiMin && passElectron;

                // The map is symmetric in (p1, p2): fill the mirrored cell with the same draw
                hTrackDrawAll->Fill(p1, p2);
                if (pass) hTrackDrawPass->Fill(p1, p2);
                if (jp != ip)
                {
                    hTrackDrawAll->Fill(p2, p1);
                    if (pass) hTrackDrawPass->Fill(p2, p1);
                }
            }
        }
    }

    // P(p1, p2) = pass / all
    TH2D *hTrackDrawP = (TH2D *)hTrackDrawPass->Clone("hTrackDrawP");
    hTrackDrawP->Divide(hTrackDrawPass, hTrackDrawAll, 1, 1, "B");
    hTrackDrawP->SetTitle(";p_{1} [GeV/c];p_{2} [GeV/c];P(pass PID)");

    // Sanity check: both kaons at 0.35 GeV/c
    int checkBin = hTrackDrawP->GetXaxis()->FindBin(0.355);
    printf("P(0.35, 0.35) = %.4f +- %.4f\n", hTrackDrawP->GetBinContent(checkBin, checkBin), hTrackDrawP->GetBinError(checkBin, checkBin));

    // ---------------------------------------------------------------------------------
    // Number of donors per box
    // ---------------------------------------------------------------------------------
    TH1D *donorsHist = new TH1D("donorsHist", ";p [GeV/c];Tracks / 10 MeV/c", nPBins, 0, pMax);
    printf("\n  p [GeV/c]    donors   removed\n");
    for (int pBin = 0; pBin < nPBins; pBin++)
    {
        donorsHist->SetBinContent(pBin + 1, boxCorrK[pBin].size());
        if (boxCorrK[pBin].size() == 0) continue;
        printf("%.2f - %.2f  %8zu  %8.0f\n", pBin * pBinWidth, (pBin + 1) * pBinWidth,
               boxCorrK[pBin].size(), removedHist->GetBinContent(pBin + 1));
    }

    // ---------------------------------------------------------------------------------
    // Plot
    // ---------------------------------------------------------------------------------
    gSystem->mkdir("plots", true);
    gStyle->SetOptStat(0);

    TCanvas *canvas = new TCanvas("canvas", "", 800, 600);
    canvas->SetLogy();
    canvas->SetLeftMargin(0.12);
    canvas->SetRightMargin(0.04);
    canvas->SetTopMargin(0.05);

    donorsHist->SetLineColor(kBlue + 1);
    donorsHist->SetLineWidth(2);
    removedHist->SetLineColor(kRed + 1);
    removedHist->SetLineWidth(2);
    donorsHist->SetMinimum(1);
    donorsHist->SetMaximum(1000 * donorsHist->GetMaximum());
    donorsHist->Draw("hist");
    removedHist->Draw("hist same");

    TLegend *legend = new TLegend(0.60, 0.20, 0.92, 0.34);
    legend->SetBorderSize(0);
    legend->AddEntry(donorsHist, "Donors (K^{+} and K^{-})", "l");
    legend->AddEntry(removedHist, "Removed as non-kaons", "l");
    legend->Draw();

    // The recipe, on the plot
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.032);
    text.DrawLatex(0.16, 0.89, "Run-19 Au+Au 200 GeV, zdcmb, hadronic 60-80%");
    text.DrawLatex(0.16, 0.84, Form("TOF kaons: %.2f < m^{2} < %.2f GeV^{2}/c^{4}, N_{hits} #geq %d", m2Min, m2Max, nHitsMin));
    text.DrawLatex(0.16, 0.79, Form("Removed: |n#sigma_{#pi}| < %.0f (p < %.2f) or n#sigma_{K}^{corr} < %.0f (p < %.2f GeV/c)", pionCutNSigmaPi, pionCutPMax, lowCutNSigmaK, lowCutPMax));
    text.DrawLatex(0.16, 0.74, Form("Boxes: 10 MeV/c in p; %.1f M donors", nDonors / 1e6));

    canvas->Print("plots/donors_per_box.pdf");
    canvas->Print("plots/donors_per_box.png");


    // ---------------------------------------------------------------------------------
    // Plot of the map
    // ---------------------------------------------------------------------------------
    TCanvas *mapCanvas = new TCanvas("mapCanvas", "", 800, 700);
    mapCanvas->SetLeftMargin(0.12);
    mapCanvas->SetRightMargin(0.15);
    mapCanvas->SetTopMargin(0.14);

    // Full scale 0 - 1. Cells that were not computed (too few donors) stay white;
    // "colz1" does not paint empty cells, so they cannot be confused with P = 0.
    // "colz1" leaves cells with content exactly 0 white, like the cells that were not computed.
    // With the electron cut some computed cells have P = 0 (both kaons on the K/e crossing):
    // draw a copy in which those are 1e-6, so they are painted dark. The saved map is unchanged.
    TH2D *hTrackDrawPDisplay = (TH2D *)hTrackDrawP->Clone("hTrackDrawPDisplay");
    for (int ix = 1; ix <= nPBins; ix++)
    {
        for (int iy = 1; iy <= nPBins; iy++)
        {
            if (hTrackDrawAll->GetBinContent(ix, iy) > 0 && hTrackDrawP->GetBinContent(ix, iy) == 0)
                hTrackDrawPDisplay->SetBinContent(ix, iy, 1e-6);
        }
    }
    hTrackDrawPDisplay->SetMinimum(0.0);
    hTrackDrawPDisplay->SetMaximum(1.0);
    hTrackDrawPDisplay->GetZaxis()->SetTitleOffset(1.3);
    hTrackDrawPDisplay->Draw("colz1");

    text.SetTextSize(0.028);
    text.DrawLatex(0.12, 0.96, "TOF kaon donors, Au+Au 200 GeV, hadronic 60-80%; one donor per kaon at its p");
    text.DrawLatex(0.12, 0.92, Form("Pass: #chi^{2}_{KK} #leq %.0f, #chi^{2}_{#pi#pi} #geq %.0f, #chi^{2}_{ee} #geq %.0f and #chi^{2}_{ee} #geq %.0f#chi^{2}_{KK}", chisqKKMax, chisqPiPiMin, chisqEEMin, chisqEEFactor));
    text.DrawLatex(0.12, 0.88, Form("%d draws per cell; boxes with fewer than %d donors left white", nDraws, nMinDonors));

    mapCanvas->Print("plots/pid_pass_map.pdf");
    mapCanvas->Print("plots/pid_pass_map.png");

    // Same map, colour scale zoomed to 0.95 - 1 to see the flat part. Cells below 0.95 are
    // painted with the lowest colour ("colz0" is not used: SetMinimum clips them instead).
    TH2D *hTrackDrawPZoom = (TH2D *)hTrackDrawP->Clone("hTrackDrawPZoom");
    for (int ix = 1; ix <= nPBins; ix++)
    {
        for (int iy = 1; iy <= nPBins; iy++)
        {
            if (hTrackDrawAll->GetBinContent(ix, iy) == 0) continue;                              // not computed
            if (hTrackDrawPZoom->GetBinContent(ix, iy) < 0.9501) hTrackDrawPZoom->SetBinContent(ix, iy, 0.9501); // clip
        }
    }
    hTrackDrawPZoom->SetMinimum(0.95);
    hTrackDrawPZoom->SetMaximum(1.0);
    hTrackDrawPZoom->Draw("colz1");
    text.DrawLatex(0.12, 0.96, "TOF kaon donors, Au+Au 200 GeV, hadronic 60-80%; one donor per kaon at its p");
    text.DrawLatex(0.12, 0.92, Form("Pass: #chi^{2}_{KK} #leq %.0f, #chi^{2}_{#pi#pi} #geq %.0f, #chi^{2}_{ee} #geq %.0f and #chi^{2}_{ee} #geq %.0f#chi^{2}_{KK}", chisqKKMax, chisqPiPiMin, chisqEEMin, chisqEEFactor));
    text.DrawLatex(0.12, 0.88, "Colour scale zoomed: cells with P < 0.95 are drawn at 0.95");
    mapCanvas->Print("plots/pid_pass_map_zoom.pdf");
    mapCanvas->Print("plots/pid_pass_map_zoom.png");

    // ---------------------------------------------------------------------------------
    // Output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open("plots/donors_per_box.root", "recreate");
    donorsHist->Write();
    removedHist->Write();
    hTrackDrawPass->Write();
    hTrackDrawAll->Write();
    hTrackDrawP->Write();
    outFile->Close();
}
