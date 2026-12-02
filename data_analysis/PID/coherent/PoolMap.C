// Run from data_analysis/PID/coherent/:
//     root -l -b -q PoolMap.C
//
// Coherent PID efficiency, method 2 (cross-check), step 1 of 2: the TOF kaon map.
//
// Same as ../incoherent/PIDPoss.C, with the coherent PID cut:
//     pass = chi2_KK <= 15        (corrected nSigmaKaon; no pion or electron cut)
//
// TOF-identified kaons ("donors") from the 60-80% hadronic sample are sorted into boxes of
// 10 MeV/c in momentum (K+ and K- together). Wrongly matched non-kaons are removed where they
// cannot be confused with a kaon:
//     p < 0.50 GeV/c: |nSigmaPion| < 3
//     p < 0.35 GeV/c: corrected nSigmaKaon < -6
// For every pair of boxes (p1, p2), one donor per kaon is drawn nDraws times;
//     P(p1, p2) = fraction of the draws that pass.
// Output: pool/pool_map.pdf/.png, pool/pool_map.root (histogram hTrackDrawP)

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TRandom3.h"
#include <cmath>
#include <cstdio>
#include <vector>

void PoolMap()
{
    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    const char *kaonFileName = "../../../data/kaon_mudst_an.root";                     // TOF kaons, 60-80%
    const char *shiftFileName = "../../../plots/track/PID/nsigmakaon_mean_vs_p.root"; // nSigmaKaon shift

    const double m2Min = 0.22, m2Max = 0.28; // GeV^2/c^4, TOF kaon mass window
    const int nHitsMin = 20;                 // same track-quality cut as the analysis

    // Rejection of non-kaons at low momentum
    const double pionCutPMax = 0.5;     // GeV/c, the pion cut is applied below this momentum
    const double pionCutNSigmaPi = 3.0; // donors with |nSigmaPion| below this are removed
    const double lowCutPMax = 0.35;     // GeV/c, the low-side cut is applied below this momentum
    const double lowCutNSigmaK = -6.0;  // donors with corrected nSigmaKaon below this are removed

    // Momentum boxes: 0 - 1 GeV/c in 10 MeV/c steps.
    const int nPBins = 100;
    const double pMax = 1.0;
    const double pBinWidth = pMax / nPBins;

    // The coherent PID cut, and the drawing
    const double chisqKKMax = 15;
    const int nDraws = 10000;
    const int nMinDonors = 30;

    // ---------------------------------------------------------------------------------
    // nSigmaKaon shift <nSigmaKaon>(p)
    // ---------------------------------------------------------------------------------
    TFile *shiftFile = TFile::Open(shiftFileName);
    TH1D *shiftHist = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    double shiftPMin = shiftHist->GetBinCenter(1);
    double shiftPMax = shiftHist->GetBinCenter(shiftHist->GetNbinsX());

    // ---------------------------------------------------------------------------------
    // Kaon tree: one entry per event, the track branches are vectors
    // ---------------------------------------------------------------------------------
    TFile *kaonFile = TFile::Open(kaonFileName);
    TTree *kaonTree = (TTree *)kaonFile->Get("KaonTree");

    std::vector<double> *trackPt = 0, *trackEta = 0, *trackM2 = 0;
    std::vector<double> *trackNSigmaKaon = 0, *trackNSigmaPion = 0;
    std::vector<unsigned short> *trackNHits = 0;

    kaonTree->SetBranchStatus("*", 0);
    for (const char *br : {"track_pt", "track_eta", "track_m2", "track_nSigmaKaon", "track_nSigmaPion", "track_nHits"})
        kaonTree->SetBranchStatus(br, 1);

    kaonTree->SetBranchAddress("track_pt", &trackPt);
    kaonTree->SetBranchAddress("track_eta", &trackEta);
    kaonTree->SetBranchAddress("track_m2", &trackM2);
    kaonTree->SetBranchAddress("track_nSigmaKaon", &trackNSigmaKaon);
    kaonTree->SetBranchAddress("track_nSigmaPion", &trackNSigmaPion);
    kaonTree->SetBranchAddress("track_nHits", &trackNHits);

    // ---------------------------------------------------------------------------------
    // The boxes: corrected nSigmaKaon of every donor.
    // Tracks without dE/dx (nSigma = -999) stay in: they are kaons that fail the PID.
    // ---------------------------------------------------------------------------------
    static std::vector<float> boxCorrK[nPBins];

    long nDonors = 0;
    Long64_t nEvents = kaonTree->GetEntries();
    for (Long64_t event = 0; event < nEvents; event++)
    {
        kaonTree->GetEntry(event);

        for (unsigned int i = 0; i < trackPt->size(); i++)
        {
            // Donor selection: TOF kaon mass, track quality, momentum range
            if ((*trackM2)[i] <= m2Min || (*trackM2)[i] >= m2Max) continue;
            if ((*trackNHits)[i] < nHitsMin) continue;
            double p = (*trackPt)[i] * std::cosh((*trackEta)[i]);
            if (p >= pMax) continue;

            // Corrected nSigmaKaon
            double shiftP = p;
            if (shiftP < shiftPMin) shiftP = shiftPMin;
            if (shiftP > shiftPMax) shiftP = shiftPMax;
            double corrK = (*trackNSigmaKaon)[i] - shiftHist->Interpolate(shiftP);

            // Rejection of non-kaons. Tracks without dE/dx (-999) are kept.
            bool hasDedx = (*trackNSigmaKaon)[i] > -900;
            bool isPion = p < pionCutPMax && std::abs((*trackNSigmaPion)[i]) < pionCutNSigmaPi;
            bool isFarBelow = p < lowCutPMax && corrK < lowCutNSigmaK;
            if (hasDedx && (isPion || isFarBelow)) continue;

            int pBin = int(p / pBinWidth); // e.g. p = 0.237 GeV/c -> bin 23 (0.23 - 0.24)
            boxCorrK[pBin].push_back(corrK);
            nDonors++;
        }
    }
    printf("TOF kaon donors: %ld\n", nDonors);

    // ---------------------------------------------------------------------------------
    // Drawing: for each pair of boxes (p1, p2), draw one donor per kaon nDraws times
    // ---------------------------------------------------------------------------------
    TH2D *hTrackDrawPass = new TH2D("hTrackDrawPass", ";p_{1} [GeV/c];p_{2} [GeV/c];Draws passing PID", nPBins, 0, pMax, nPBins, 0, pMax);
    TH2D *hTrackDrawAll = new TH2D("hTrackDrawAll", ";p_{1} [GeV/c];p_{2} [GeV/c];Draws", nPBins, 0, pMax, nPBins, 0, pMax);
    hTrackDrawPass->Sumw2();
    hTrackDrawAll->Sumw2();

    TRandom3 rng(12345); // fixed seed: the map is the same every time the macro runs

    for (int ip = 0; ip < nPBins; ip++)
    {
        if ((int)boxCorrK[ip].size() < nMinDonors) continue; // too few donors: box not used

        for (int jp = ip; jp < nPBins; jp++)
        {
            if ((int)boxCorrK[jp].size() < nMinDonors) continue;

            double p1 = (ip + 0.5) * pBinWidth;
            double p2 = (jp + 0.5) * pBinWidth;

            for (int draw = 0; draw < nDraws; draw++)
            {
                double corrK1 = boxCorrK[ip][rng.Integer(boxCorrK[ip].size())];
                double corrK2 = boxCorrK[jp][rng.Integer(boxCorrK[jp].size())];
                double chisqKK = corrK1 * corrK1 + corrK2 * corrK2;
                bool pass = chisqKK <= chisqKKMax;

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

    // A few values on the diagonal
    printf("\n both kaons at p [GeV/c]    P(chi2_KK <= %.0f)\n", chisqKKMax);
    for (double p : {0.175, 0.205, 0.255, 0.305, 0.405})
    {
        int bin = hTrackDrawP->GetXaxis()->FindBin(p);
        printf("        %.2f - %.2f           %.4f +- %.4f\n", hTrackDrawP->GetXaxis()->GetBinLowEdge(bin), hTrackDrawP->GetXaxis()->GetBinUpEdge(bin),
               hTrackDrawP->GetBinContent(bin, bin), hTrackDrawP->GetBinError(bin, bin));
    }

    // ---------------------------------------------------------------------------------
    // Plot: the map in the coherent momentum range, colour scale 0.95 - 1
    // ---------------------------------------------------------------------------------
    gSystem->mkdir("pool", true);
    gStyle->SetOptStat(0);

    TCanvas *canvas = new TCanvas("canvas", "", 800, 700);
    canvas->SetLeftMargin(0.12);
    canvas->SetRightMargin(0.15);
    canvas->SetTopMargin(0.14);

    // Copy for drawing: cells below 0.95 are drawn at 0.95; cells not computed stay white
    TH2D *hDraw = (TH2D *)hTrackDrawP->Clone("hDraw");
    for (int ix = 1; ix <= nPBins; ix++)
        for (int iy = 1; iy <= nPBins; iy++)
            if (hTrackDrawAll->GetBinContent(ix, iy) > 0 && hDraw->GetBinContent(ix, iy) < 0.9501) hDraw->SetBinContent(ix, iy, 0.9501);
    hDraw->GetXaxis()->SetRangeUser(0, 0.5);
    hDraw->GetYaxis()->SetRangeUser(0, 0.5);
    hDraw->SetMinimum(0.95);
    hDraw->SetMaximum(1.0);
    hDraw->GetZaxis()->SetTitleOffset(1.4);
    hDraw->Draw("colz1");

    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.028);
    text.DrawLatex(0.12, 0.96, "TOF kaon donors, Au+Au 200 GeV, hadronic 60-80%; one donor per kaon at its p");
    text.DrawLatex(0.12, 0.92, Form("Pass: #chi^{2}_{KK} #leq %.0f (corrected n#sigma_{K}), the coherent PID cut", chisqKKMax));
    text.DrawLatex(0.12, 0.88, Form("%d draws per cell; boxes with fewer than %d donors left white", nDraws, nMinDonors));

    canvas->Print("pool/pool_map.pdf");
    canvas->Print("pool/pool_map.png");

    TFile *outFile = TFile::Open("pool/pool_map.root", "RECREATE");
    hTrackDrawPass->Write();
    hTrackDrawAll->Write();
    hTrackDrawP->Write();
    outFile->Close();
}
