// Run from data_analysis/ after skim_intime.C:
//     root -l -b -q 'fill_histograms.C(0)'     coherent    -> hist_coherent.root, mass_coherent.pdf/.png, check_coherent.pdf/.png
//     root -l -b -q 'fill_histograms.C(1)'     incoherent  -> hist_incoherent.root, mass_incoherent.pdf/.png, check_incoherent.pdf/.png
//
// Fills histograms from the in-time skim, every one twice:
//     <name>        weighted with the pileup weight w (errors from the sum of w^2)
//     <name>_raw    unweighted
// and for both signs: names start with "uls_" or "ls_".
//
// Mass spectra (all pairs of the skim; binning of the analysis note):
//     mass_all, mass_y<k>, mass_pt<k>          k = analysis bin
// Pairs inside the mass window 1.00 < M < 1.04 GeV/c^2 (no background subtraction):
//     pair_y, pair_pt                          in the analysis bins: the weighted window counts
//     kaon_pt, kaon_eta                        both tracks
//     kaon_nhits_fit, kaon_nhits_dedx          both tracks; nhits_fit = raw nHitsFit, as in the MC
//     zdc_rate, zdc_east_rate, zdc_west_rate   scalers of the event [Hz]
//     run                                      one bin per run, in run order
// No mass fit is done here.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>

void fill_histograms(int sample = 0)
{
    const char *sampleName = sample == 0 ? "coherent" : "incoherent";
    const char *signName[2] = {"uls", "ls"};
    const char *kindSuffix[2] = {"", "_raw"}; // kind 0 = weighted, 1 = unweighted

    // ---------------------------------------------------------------------------------
    // Binning of the analysis note
    // ---------------------------------------------------------------------------------
    const double kaonMass = 0.493677;
    const double massLow = 2 * kaonMass, massHigh = 1.2; // GeV/c^2
    int nMassBins = sample == 0 ? 40 : 140;

    int nYBins, nPtBins;
    double yEdges[10], ptEdges[10];
    if (sample == 0)
    {
        nYBins = 3;
        double y[4] = {-0.5, -0.25, 0.25, 0.5};
        for (int k = 0; k <= nYBins; k++) yEdges[k] = y[k];
        nPtBins = 4;
        double pt[5] = {0, 0.03, 0.05, 0.065, 0.10}; // GeV/c
        for (int k = 0; k <= nPtBins; k++) ptEdges[k] = pt[k];
    }
    else
    {
        nYBins = 5;
        double y[6] = {-0.5, -0.3, -0.1, 0.1, 0.3, 0.5};
        for (int k = 0; k <= nYBins; k++) yEdges[k] = y[k];
        nPtBins = 7;
        double pt[8] = {0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9}; // GeV/c
        for (int k = 0; k <= nPtBins; k++) ptEdges[k] = pt[k];
    }
    double kaonPtMax = sample == 0 ? 0.3 : 0.8; // GeV/c

    // ---------------------------------------------------------------------------------
    // Input skim
    // ---------------------------------------------------------------------------------
    TFile *skim = TFile::Open(Form("intime_%s.root", sampleName));

    // Runs in order, from the all-event scaler table: one histogram bin per run.
    TTree *table = (TTree *)skim->Get("zdc_rate_table");
    Int_t tableRun = 0;
    table->SetBranchAddress("run_number", &tableRun);
    std::map<int, int> runIndex;
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        runIndex[tableRun] = 0;
    }
    int nRuns = 0;
    for (auto &entry : runIndex) entry.second = nRuns++;

    // ---------------------------------------------------------------------------------
    // Histograms: [sign][kind]
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *massAll[2][2], *massY[2][2][10], *massPt[2][2][10];
    TH1D *pairY[2][2], *pairPt[2][2], *kaonPt[2][2], *kaonEta[2][2], *kaonNHitsFit[2][2], *kaonNHitsDEdx[2][2];
    TH1D *zdcRate[2][2], *zdcEastRate[2][2], *zdcWestRate[2][2], *runHist[2][2];
    for (int sign = 0; sign < 2; sign++)
    {
        for (int kind = 0; kind < 2; kind++)
        {
            TString pre = Form("%s_", signName[sign]);
            TString suf = kindSuffix[kind];
            const char *massTitle = ";M_{KK} [GeV/c^{2}];pairs";
            massAll[sign][kind] = new TH1D(pre + "mass_all" + suf, massTitle, nMassBins, massLow, massHigh);
            for (int k = 0; k < nYBins; k++) massY[sign][kind][k] = new TH1D(pre + Form("mass_y%d", k) + suf, massTitle, nMassBins, massLow, massHigh);
            for (int k = 0; k < nPtBins; k++) massPt[sign][kind][k] = new TH1D(pre + Form("mass_pt%d", k) + suf, massTitle, nMassBins, massLow, massHigh);
            pairY[sign][kind] = new TH1D(pre + "pair_y" + suf, ";pair y;pairs in the mass window", nYBins, yEdges);
            pairPt[sign][kind] = new TH1D(pre + "pair_pt" + suf, ";pair p_{T} [GeV/c];pairs in the mass window", nPtBins, ptEdges);
            kaonPt[sign][kind] = new TH1D(pre + "kaon_pt" + suf, ";kaon p_{T} [GeV/c];tracks", 30, 0, kaonPtMax);
            kaonEta[sign][kind] = new TH1D(pre + "kaon_eta" + suf, ";kaon #eta;tracks", 30, -1.5, 1.5);
            kaonNHitsFit[sign][kind] = new TH1D(pre + "kaon_nhits_fit" + suf, ";N_{hits fit} (raw, as in the MC);tracks", 80, 0.5, 80.5);
            kaonNHitsDEdx[sign][kind] = new TH1D(pre + "kaon_nhits_dedx" + suf, ";N_{hits dE/dx};tracks", 80, 0.5, 80.5);
            zdcRate[sign][kind] = new TH1D(pre + "zdc_rate" + suf, ";ZDC coincidence rate [Hz];pairs", 27, 1300, 6700);
            zdcEastRate[sign][kind] = new TH1D(pre + "zdc_east_rate" + suf, ";ZDC East rate [Hz];pairs", 30, 0, 60000);
            zdcWestRate[sign][kind] = new TH1D(pre + "zdc_west_rate" + suf, ";ZDC West rate [Hz];pairs", 30, 0, 60000);
            runHist[sign][kind] = new TH1D(pre + "run" + suf, ";;pairs", nRuns, 0, nRuns);
            for (auto &entry : runIndex) runHist[sign][kind]->GetXaxis()->SetBinLabel(entry.second + 1, Form("%d", entry.first));
        }
    }
    // Errors from the sum of w^2 for everything booked above.
    TIter next(gROOT->GetList());
    while (TObject *object = next())
    {
        if (object->InheritsFrom("TH1")) ((TH1 *)object)->Sumw2();
    }

    // ---------------------------------------------------------------------------------
    // Loop over the two signs and their pairs
    // ---------------------------------------------------------------------------------
    for (int sign = 0; sign < 2; sign++)
    {
        TTree *tree = (TTree *)skim->Get(signName[sign]);
        Double_t mass, pt, y, w, kPt[2], kEta[2], rate, rateEast, rateWest;
        Int_t inWindow, run, nHitsFit[2], nHitsDEdx[2];
        tree->SetBranchAddress("mass", &mass);
        tree->SetBranchAddress("pair_pt", &pt);
        tree->SetBranchAddress("pair_y", &y);
        tree->SetBranchAddress("w", &w);
        tree->SetBranchAddress("in_window", &inWindow);
        tree->SetBranchAddress("kaon1_pt", &kPt[0]);
        tree->SetBranchAddress("kaon2_pt", &kPt[1]);
        tree->SetBranchAddress("kaon1_eta", &kEta[0]);
        tree->SetBranchAddress("kaon2_eta", &kEta[1]);
        tree->SetBranchAddress("kaon1_nhits_fit", &nHitsFit[0]);
        tree->SetBranchAddress("kaon2_nhits_fit", &nHitsFit[1]);
        tree->SetBranchAddress("kaon1_nhits_dedx", &nHitsDEdx[0]);
        tree->SetBranchAddress("kaon2_nhits_dedx", &nHitsDEdx[1]);
        tree->SetBranchAddress("run", &run);
        tree->SetBranchAddress("zdc_rate", &rate);
        tree->SetBranchAddress("zdc_east_rate", &rateEast);
        tree->SetBranchAddress("zdc_west_rate", &rateWest);

        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);

            // Analysis bin of the pair (-1 if outside).
            int yBin = -1, ptBin = -1;
            for (int k = 0; k < nYBins; k++)
                if (y >= yEdges[k] && y < yEdges[k + 1]) yBin = k;
            for (int k = 0; k < nPtBins; k++)
                if (pt >= ptEdges[k] && pt < ptEdges[k + 1]) ptBin = k;

            // kind 0: weight w; kind 1: weight 1.
            for (int kind = 0; kind < 2; kind++)
            {
                double fillWeight = kind == 0 ? w : 1;

                // Mass spectra: all pairs of the skim.
                massAll[sign][kind]->Fill(mass, fillWeight);
                if (yBin >= 0) massY[sign][kind][yBin]->Fill(mass, fillWeight);
                if (ptBin >= 0) massPt[sign][kind][ptBin]->Fill(mass, fillWeight);

                // Everything else: pairs inside the mass window.
                if (!inWindow) continue;
                pairY[sign][kind]->Fill(y, fillWeight);
                pairPt[sign][kind]->Fill(pt, fillWeight);
                for (int track = 0; track < 2; track++)
                {
                    kaonPt[sign][kind]->Fill(kPt[track], fillWeight);
                    kaonEta[sign][kind]->Fill(kEta[track], fillWeight);
                    kaonNHitsFit[sign][kind]->Fill(nHitsFit[track], fillWeight);
                    kaonNHitsDEdx[sign][kind]->Fill(nHitsDEdx[track], fillWeight);
                }
                zdcRate[sign][kind]->Fill(rate, fillWeight);
                zdcEastRate[sign][kind]->Fill(rateEast, fillWeight);
                zdcWestRate[sign][kind]->Fill(rateWest, fillWeight);
                if (runIndex.count(run)) runHist[sign][kind]->Fill(runIndex[run], fillWeight);
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Table: pairs in the mass window per analysis bin (no background subtraction)
    // ---------------------------------------------------------------------------------
    printf("\n%s, pairs in the mass window 1.00 < M < 1.04 (no background subtraction)\n", sampleName);
    printf("%-24s %8s %18s %8s %14s\n", "bin", "ULS raw", "ULS weighted", "LS raw", "LS weighted");
    for (int k = 0; k < nYBins; k++)
        printf("y  %5.2f to %5.2f         %8.0f %9.2f +- %5.2f %8.0f %7.2f +- %4.2f\n", yEdges[k], yEdges[k + 1], pairY[0][1]->GetBinContent(k + 1),
               pairY[0][0]->GetBinContent(k + 1), pairY[0][0]->GetBinError(k + 1), pairY[1][1]->GetBinContent(k + 1),
               pairY[1][0]->GetBinContent(k + 1), pairY[1][0]->GetBinError(k + 1));
    for (int k = 0; k < nPtBins; k++)
        printf("pT %5.3f to %5.3f GeV/c %8.0f %9.2f +- %5.2f %8.0f %7.2f +- %4.2f\n", ptEdges[k], ptEdges[k + 1], pairPt[0][1]->GetBinContent(k + 1),
               pairPt[0][0]->GetBinContent(k + 1), pairPt[0][0]->GetBinError(k + 1), pairPt[1][1]->GetBinContent(k + 1),
               pairPt[1][0]->GetBinContent(k + 1), pairPt[1][0]->GetBinError(k + 1));
    printf("all                      %8.0f %9.2f            %8.0f %7.2f\n", pairY[0][1]->Integral(), pairY[0][0]->Integral(), pairY[1][1]->Integral(),
           pairY[1][0]->Integral());

    // ---------------------------------------------------------------------------------
    // Save every histogram
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("hist_%s.root", sampleName), "RECREATE");
    TIter nextToWrite(gROOT->GetList());
    while (TObject *object = nextToWrite())
    {
        if (object->InheritsFrom("TH1")) object->Write();
    }
    out->Close();

    // ---------------------------------------------------------------------------------
    // Plot 1: mass spectra. ULS weighted (black), ULS raw (gray), LS weighted (blue).
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    int nPads = 1 + nYBins + nPtBins;
    int nColumns = sample == 0 ? 4 : 5;
    int nRows = (nPads + nColumns - 1) / nColumns;
    TCanvas *cMass = new TCanvas("c_mass", "", 320 * nColumns, 300 * nRows);
    cMass->Divide(nColumns, nRows);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.05);
    for (int pad = 0; pad < nPads; pad++)
    {
        cMass->cd(pad + 1);
        gPad->SetTopMargin(0.10);
        TH1D *weighted, *raw, *ls;
        TString label;
        if (pad == 0)
        {
            weighted = massAll[0][0];
            raw = massAll[0][1];
            ls = massAll[1][0];
            label = Form("%s, all pairs", sampleName);
        }
        else if (pad <= nYBins)
        {
            int k = pad - 1;
            weighted = massY[0][0][k];
            raw = massY[0][1][k];
            ls = massY[1][0][k];
            label = Form("%.2f #leq y < %.2f", yEdges[k], yEdges[k + 1]);
        }
        else
        {
            int k = pad - 1 - nYBins;
            weighted = massPt[0][0][k];
            raw = massPt[0][1][k];
            ls = massPt[1][0][k];
            label = Form("%.3f #leq p_{T} < %.3f GeV/c", ptEdges[k], ptEdges[k + 1]);
        }
        raw->SetLineColor(kGray + 1);
        raw->SetMinimum(0);
        raw->SetMaximum(1.35 * raw->GetMaximum() + 1);
        raw->Draw("HIST");
        weighted->SetMarkerStyle(20);
        weighted->SetMarkerSize(0.5);
        weighted->SetLineColor(kBlack);
        weighted->Draw("E SAME");
        ls->SetLineColor(kBlue);
        ls->Draw("HIST SAME");
        text.DrawLatex(0.14, 0.93, label);
        if (pad == 0)
        {
            TLegend *legend = new TLegend(0.45, 0.62, 0.88, 0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(weighted, "ULS, pileup weighted", "lp");
            legend->AddEntry(raw, "ULS, unweighted", "l");
            legend->AddEntry(ls, "LS, pileup weighted", "l");
            legend->Draw();
        }
    }
    cMass->Print(Form("mass_%s.pdf", sampleName));
    cMass->Print(Form("mass_%s.png", sampleName));

    // ---------------------------------------------------------------------------------
    // Plot 2: mass-window pairs. Weighted (black) and unweighted (gray), unlike-sign.
    // ---------------------------------------------------------------------------------
    TCanvas *cCheck = new TCanvas("c_check", "", 1600, 900);
    cCheck->Divide(4, 3);
    TH1D *weightedList[10] = {pairY[0][0], pairPt[0][0], kaonPt[0][0], kaonEta[0][0], kaonNHitsFit[0][0],
                              kaonNHitsDEdx[0][0], zdcRate[0][0], zdcEastRate[0][0], zdcWestRate[0][0], runHist[0][0]};
    TH1D *rawList[10] = {pairY[0][1], pairPt[0][1], kaonPt[0][1], kaonEta[0][1], kaonNHitsFit[0][1],
                         kaonNHitsDEdx[0][1], zdcRate[0][1], zdcEastRate[0][1], zdcWestRate[0][1], runHist[0][1]};
    for (int pad = 0; pad < 10; pad++)
    {
        cCheck->cd(pad + 1);
        gPad->SetTopMargin(0.10);
        if (pad == 9) gPad->SetBottomMargin(0.25);
        rawList[pad]->SetLineColor(kGray + 1);
        rawList[pad]->SetMinimum(0);
        rawList[pad]->SetMaximum(1.35 * rawList[pad]->GetMaximum() + 1);
        if (pad == 9) rawList[pad]->GetXaxis()->LabelsOption("v");
        rawList[pad]->Draw("HIST");
        weightedList[pad]->SetMarkerStyle(20);
        weightedList[pad]->SetMarkerSize(0.5);
        weightedList[pad]->SetLineColor(kBlack);
        weightedList[pad]->Draw("E SAME");
        if (pad == 0)
        {
            TLegend *legend = new TLegend(0.30, 0.15, 0.80, 0.35);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(weightedList[pad], "pileup weighted", "lp");
            legend->AddEntry(rawList[pad], "unweighted", "l");
            legend->Draw();
            text.DrawLatex(0.14, 0.93, Form("%s, ULS, 1.00 < M < 1.04 GeV/c^{2}", sampleName));
        }
    }
    cCheck->Print(Form("check_%s.pdf", sampleName));
    cCheck->Print(Form("check_%s.png", sampleName));
}
