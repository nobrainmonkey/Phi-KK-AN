// Run from results/intermediate/:   root -l -b -q 'step12_pid_map.C("nominal")'
//
// STEP 12. PID pass probability of a kaon pair, from TOF-identified kaons in data ("donors").
// (Copy of data_analysis/PID/incoherent/PIDPoss.C; the PID cuts and the hit cut come from cuts.h.)
//
// Reads
//   inputKaonTofPool                                              tree KaonTree: TOF kaons, hadronic 60-80%
//   output/<variation>/nsigma_kaon_shift/nsigma_kaon_shift.root   hMeanNSigmaKaon (step 2)
// Writes, in output/<variation>/pid_map/
//   pid_map.root            TH2D hTrackDrawP     P(p1, p2) = probability that a kaon pair with momenta
//                                                p1, p2 passes the PID cuts (the map used by step 13)
//                           TH2D hTrackDrawPass, hTrackDrawAll   passing draws and all draws
//                           TH1D donorsHist, removedHist         donors and removed non-kaons per momentum box
//   donors_per_box.pdf/.png     the number of donors in each box
//   pid_pass_map.pdf/.png       the map
//   pid_pass_map_zoom.pdf/.png  the map with the colour scale zoomed to 0.95 - 1
//   pid_map.txt                 the numbers
//
// Method
//   1. Donors: TOF kaons (m2 window), nhits >= cutNHitsMin, p < 1 GeV/c, sorted into boxes of
//      10 MeV/c in momentum (K+ and K- together: their dE/dx response is the same). Each donor
//      keeps its own dE/dx response together: corrected nSigmaKaon (nSigmaKaon - shift(p)) and
//      nSigmaPion.
//      The TOF sample contains wrongly matched non-kaons (flat in p, about 1100 per 10 MeV/c),
//      mostly pions. Two cuts remove them where they cannot be confused with a kaon:
//        p < 0.50 GeV/c: |nSigmaPion| < 3. A real kaon is more than 8 sigma above the pion band.
//        p < 0.35 GeV/c: corrected nSigmaKaon < -6. Everything else far below the kaon band
//                        (electrons too); the region between -12 and -3 sigma is empty.
//      Above 0.5 GeV/c the bands approach and no cut is made.
//   2. For every pair of boxes (p1, p2): draw one donor per kaon, 10000 times, and count how often
//          chi2_KK   = corrK1^2 + corrK2^2 <= cutChi2KKMax    and
//          chi2_pipi = nSigmaPion1^2 + nSigmaPion2^2 >= cutChi2PiPiMin.
//      P(p1, p2) = passing draws / draws. Boxes with fewer than 30 donors are not used.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TRandom3.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include "cuts.h"
#include "inputs.h"

void step12_pid_map(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pid_map");

    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    const double m2Min = 0.22, m2Max = 0.28; // GeV^2/c^4, TOF kaon mass window
    // Donor track quality: nhits >= cutNHitsMin (cuts.h), the same cut as the analysis.

    // Rejection of non-kaons at low momentum, where the pion band is far from the kaon band
    const double pionCutPMax = 0.5;     // GeV/c, the pion cut is applied below this momentum
    const double pionCutNSigmaPi = 3.0; // donors with |nSigmaPion| below this are removed
    const double lowCutPMax = 0.35;     // GeV/c, the low-side cut is applied below this momentum
    const double lowCutNSigmaK = -6.0;  // donors with corrected nSigmaKaon below this are removed

    // Momentum boxes: 0 - 1 GeV/c in 10 MeV/c steps.
    const int nPBins = 100;
    const double pMax = 1.0;
    const double pBinWidth = pMax / nPBins;

    // PID cuts of the pair: chi2_KK <= cutChi2KKMax, chi2_pipi >= cutChi2PiPiMin (cuts.h).
    int nDraws = 10000;  // draws per cell of the map
    int nMinDonors = 30; // boxes with fewer donors are not used

    // ---------------------------------------------------------------------------------
    // nSigmaKaon shift <nSigmaKaon>(p), measured with TOF kaons (step 2)
    // ---------------------------------------------------------------------------------
    TFile *shiftFile = TFile::Open("output/" + variation + "/nsigma_kaon_shift/nsigma_kaon_shift.root");
    TH1D *shiftHist = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    // Interpolate() is only defined between the first and the last bin centre.
    double shiftPMin = shiftHist->GetBinCenter(1);
    double shiftPMax = shiftHist->GetBinCenter(shiftHist->GetNbinsX());

    // ---------------------------------------------------------------------------------
    // Kaon tree: one entry per event, the track branches are vectors
    // ---------------------------------------------------------------------------------
    TFile *kaonFile = TFile::Open(inputKaonTofPool);
    TTree *kaonTree = (TTree *)kaonFile->Get("KaonTree");

    std::vector<double> *trackPt = 0, *trackEta = 0, *trackM2 = 0;
    std::vector<double> *trackNSigmaKaon = 0, *trackNSigmaPion = 0;
    std::vector<unsigned short> *trackNHits = 0;

    kaonTree->SetBranchStatus("*", 0); // read only the branches used below
    kaonTree->SetBranchStatus("track_pt", 1);
    kaonTree->SetBranchStatus("track_eta", 1);
    kaonTree->SetBranchStatus("track_m2", 1);
    kaonTree->SetBranchStatus("track_nSigmaKaon", 1);
    kaonTree->SetBranchStatus("track_nSigmaPion", 1);
    kaonTree->SetBranchStatus("track_nHits", 1);

    kaonTree->SetBranchAddress("track_pt", &trackPt);
    kaonTree->SetBranchAddress("track_eta", &trackEta);
    kaonTree->SetBranchAddress("track_m2", &trackM2);
    kaonTree->SetBranchAddress("track_nSigmaKaon", &trackNSigmaKaon);
    kaonTree->SetBranchAddress("track_nSigmaPion", &trackNSigmaPion);
    kaonTree->SetBranchAddress("track_nHits", &trackNHits);

    // ---------------------------------------------------------------------------------
    // The boxes. The same index in the two vectors of a box is the SAME donor track.
    // Tracks without dE/dx (nSigma = -999) stay in: they are kaons that fail the PID.
    // ---------------------------------------------------------------------------------
    static std::vector<float> boxCorrK[nPBins]; // nSigmaKaon - shift(p)
    static std::vector<float> boxPi[nPBins];    // nSigmaPion

    // Removed non-kaons per momentum bin, only to show them on the plot
    TH1D *removedHist = new TH1D("removedHist", ";p [GeV/c];Tracks / 10 MeV/c", nPBins, 0, pMax);

    // ---------------------------------------------------------------------------------
    // Loop over the events and their tracks: fill the boxes
    // ---------------------------------------------------------------------------------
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
            if ((*trackNHits)[i] < cutNHitsMin) continue;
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
            nDonors++;
        }
    }

    // The summary file: every printed line goes there too.
    FILE *summary = fopen(outDir + "pid_map.txt", "w");
    fprintf(summary, "# PID pass probability map, %s, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "# donors: %.2f < m2 < %.2f GeV^2/c^4, nhits >= %d, p < %g GeV/c; pass: chi2_KK <= %g and chi2_pipi >= %g\n", m2Min, m2Max,
            cutNHitsMin, pMax, cutChi2KKMax, cutChi2PiPiMin);
    printf("TOF kaon donors: %ld (removed as non-kaons: %ld)\n", nDonors, nRemoved);
    fprintf(summary, "TOF kaon donors: %ld (removed as non-kaons: %ld)\n", nDonors, nRemoved);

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
    fprintf(summary, "Boxes with fewer than %d donors (not used):", nMinDonors);
    for (int ip = 0; ip < nPBins; ip++)
    {
        if ((int)boxCorrK[ip].size() < nMinDonors)
        {
            printf(" %d", ip);
            fprintf(summary, " %d", ip);
        }
    }
    printf("\n");
    fprintf(summary, "\n");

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
                // one donor per kaon: the SAME index gives its nSigmaKaon and its nSigmaPion
                int donor1 = rng.Integer(boxCorrK[ip].size());
                int donor2 = rng.Integer(boxCorrK[jp].size());
                double corrK1 = boxCorrK[ip][donor1];
                double corrK2 = boxCorrK[jp][donor2];
                double corrPi1 = boxPi[ip][donor1];
                double corrPi2 = boxPi[jp][donor2];

                double chisqKK = corrK1 * corrK1 + corrK2 * corrK2;
                double chisqPiPi = corrPi1 * corrPi1 + corrPi2 * corrPi2;
                bool pass = chisqKK <= cutChi2KKMax && chisqPiPi >= cutChi2PiPiMin;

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
    fprintf(summary, "P(0.35, 0.35) = %.4f +- %.4f\n", hTrackDrawP->GetBinContent(checkBin, checkBin), hTrackDrawP->GetBinError(checkBin, checkBin));

    // ---------------------------------------------------------------------------------
    // Number of donors per box
    // ---------------------------------------------------------------------------------
    TH1D *donorsHist = new TH1D("donorsHist", ";p [GeV/c];Tracks / 10 MeV/c", nPBins, 0, pMax);
    printf("\n  p [GeV/c]    donors   removed   P(p, p)\n");
    fprintf(summary, "\n  p [GeV/c]    donors   removed   P(p, p)\n");
    for (int pBin = 0; pBin < nPBins; pBin++)
    {
        donorsHist->SetBinContent(pBin + 1, boxCorrK[pBin].size());
        if (boxCorrK[pBin].size() == 0) continue;
        printf("%.2f - %.2f  %8zu  %8.0f    %.4f\n", pBin * pBinWidth, (pBin + 1) * pBinWidth, boxCorrK[pBin].size(),
               removedHist->GetBinContent(pBin + 1), hTrackDrawP->GetBinContent(pBin + 1, pBin + 1));
        fprintf(summary, "%.2f - %.2f  %8zu  %8.0f    %.4f\n", pBin * pBinWidth, (pBin + 1) * pBinWidth, boxCorrK[pBin].size(),
                removedHist->GetBinContent(pBin + 1), hTrackDrawP->GetBinContent(pBin + 1, pBin + 1));
    }
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Plot: donors per box
    // ---------------------------------------------------------------------------------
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
    text.DrawLatex(0.16, 0.89, "Au+Au, Run 19 200 GeV, zdcmb, hadronic 60-80%");
    text.DrawLatex(0.16, 0.84, Form("TOF kaons: %.2f < m^{2} < %.2f GeV^{2}/c^{4}, N_{hits} #geq %d", m2Min, m2Max, cutNHitsMin));
    text.DrawLatex(0.16, 0.79, Form("Removed: |n#sigma_{#pi}| < %.0f (p < %.2f) or n#sigma_{K}^{corr} < %.0f (p < %.2f GeV/c)", pionCutNSigmaPi, pionCutPMax, lowCutNSigmaK, lowCutPMax));
    text.DrawLatex(0.16, 0.74, Form("Boxes: 10 MeV/c in p; %.1f M donors", nDonors / 1e6));

    canvas->Print(outDir + "donors_per_box.pdf");
    canvas->Print(outDir + "donors_per_box.png");

    // ---------------------------------------------------------------------------------
    // Plot of the map
    // ---------------------------------------------------------------------------------
    TCanvas *mapCanvas = new TCanvas("mapCanvas", "", 800, 700);
    mapCanvas->SetLeftMargin(0.12);
    mapCanvas->SetRightMargin(0.15);
    mapCanvas->SetTopMargin(0.14);

    // Full scale 0 - 1. Cells that were not computed (too few donors) stay white;
    // "colz1" does not paint empty cells, so they cannot be confused with P = 0.
    hTrackDrawP->SetMinimum(0.0);
    hTrackDrawP->SetMaximum(1.0);
    hTrackDrawP->GetZaxis()->SetTitleOffset(1.3);
    hTrackDrawP->Draw("colz1");

    text.SetTextSize(0.028);
    text.DrawLatex(0.12, 0.96, "TOF kaon donors, Au+Au 200 GeV, hadronic 60-80%; one donor per kaon at its p");
    text.DrawLatex(0.12, 0.92, Form("Pass: #chi^{2}_{KK} #leq %g (corrected n#sigma_{K}) and #chi^{2}_{#pi#pi} #geq %g", cutChi2KKMax, cutChi2PiPiMin));
    text.DrawLatex(0.12, 0.88, Form("%d draws per cell; boxes with fewer than %d donors left white", nDraws, nMinDonors));

    mapCanvas->Print(outDir + "pid_pass_map.pdf");
    mapCanvas->Print(outDir + "pid_pass_map.png");

    // Same map, colour scale zoomed to 0.95 - 1 to see the flat part. Cells below 0.95 are
    // painted with the lowest colour ("colz0" is not used: SetMinimum clips them instead).
    TH2D *hTrackDrawPZoom = (TH2D *)hTrackDrawP->Clone("hTrackDrawPZoom");
    for (int ix = 1; ix <= nPBins; ix++)
    {
        for (int iy = 1; iy <= nPBins; iy++)
        {
            if (hTrackDrawAll->GetBinContent(ix, iy) == 0) continue;                                             // not computed
            if (hTrackDrawPZoom->GetBinContent(ix, iy) < 0.9501) hTrackDrawPZoom->SetBinContent(ix, iy, 0.9501); // clip
        }
    }
    hTrackDrawPZoom->SetMinimum(0.95);
    hTrackDrawPZoom->SetMaximum(1.0);
    hTrackDrawPZoom->Draw("colz1");
    text.DrawLatex(0.12, 0.96, "TOF kaon donors, Au+Au 200 GeV, hadronic 60-80%; one donor per kaon at its p");
    text.DrawLatex(0.12, 0.92, Form("Pass: #chi^{2}_{KK} #leq %g (corrected n#sigma_{K}) and #chi^{2}_{#pi#pi} #geq %g", cutChi2KKMax, cutChi2PiPiMin));
    text.DrawLatex(0.12, 0.88, "Colour scale zoomed: cells with P < 0.95 are drawn at 0.95");
    mapCanvas->Print(outDir + "pid_pass_map_zoom.pdf");
    mapCanvas->Print(outDir + "pid_pass_map_zoom.png");

    // ---------------------------------------------------------------------------------
    // Output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open(outDir + "pid_map.root", "recreate");
    donorsHist->Write();
    removedHist->Write();
    hTrackDrawPass->Write();
    hTrackDrawAll->Write();
    hTrackDrawP->Write();
    outFile->Close();
}
