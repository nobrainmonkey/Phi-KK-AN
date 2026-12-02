// Run from plots/efficiency/:   root -l -b -q pid_tof_samples.C
//
// THE TWO TOF-KAON SAMPLES HAVE THE SAME dE/dx RESPONSE.
// The nSigmaKaon calibration (chain step 2) uses TOF-identified kaons of 70-80% central hadronic Au+Au
// (data/kaon_mudst.root); the PID map of the incoherent analysis (chain step 12) uses a larger sample of
// 60-80% central collisions (data/kaon_mudst_an.root). This macro compares the nSigmaKaon response of the two,
// with the selection and the fit of step 2:
//     0.22 < m^2 < 0.27 GeV^2/c^4, |nSigmaKaon| < 5; momentum bins of 0.1 GeV/c from 0.1 to 1.0 GeV/c (the range
//     of the PID map); Gaussian fit of nSigmaKaon in [-5, 5] in every momentum bin.
//
// Writes, in this folder:
//   pid_tof_samples_mean.pdf    fitted mean of nSigmaKaon against momentum, the two samples
//   pid_tof_samples_width.pdf   fitted Gaussian width against momentum, the two samples
//   pid_tof_samples_shape.pdf   nSigmaKaon of the two samples for 0.3 < p < 0.4 GeV/c, unit area
//   pid_tof_samples.root        the histograms (made once: the 60-80% file is 3.8 GB; delete the file to refill)
//   pid_tof_samples.txt         the numbers
//
// Reads   ../../data/kaon_mudst.root, ../../data/kaon_mudst_an.root     tree KaonTree (one entry per event, track vectors)
#include "../NoteStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <vector>

void pid_tof_samples()
{
    setNoteStyle();
    const int nSamples = 2;
    const char *inputName[nSamples] = {"../../data/kaon_mudst.root", "../../data/kaon_mudst_an.root"};
    const char *sampleLabel[nSamples] = {"70#minus80% (calibration)", "60#minus80% (PID map)"};
    const char *sampleTag[nSamples] = {"cent7080", "cent6080"};
    const int nP = 9;
    const double pLow = 0.1, pStep = 0.1; // GeV/c

    // ---------------------------------------------------------------------------------
    // Fill the nSigmaKaon histograms of every momentum bin, once
    // ---------------------------------------------------------------------------------
    TString cacheName = "pid_tof_samples.root";
    if (gSystem->AccessPathName(cacheName)) // true: the file does not exist
    {
        TFile *cache = new TFile(cacheName, "RECREATE");
        for (int s = 0; s < nSamples; s++)
        {
            TFile *file = TFile::Open(inputName[s]);
            TTree *tree = (TTree *)file->Get("KaonTree");
            std::vector<double> *trackPt = 0, *trackEta = 0, *trackNSigmaKaon = 0, *trackM2 = 0;
            tree->SetBranchStatus("*", 0);
            tree->SetBranchStatus("track_pt", 1);
            tree->SetBranchStatus("track_eta", 1);
            tree->SetBranchStatus("track_nSigmaKaon", 1);
            tree->SetBranchStatus("track_m2", 1);
            tree->SetBranchAddress("track_pt", &trackPt);
            tree->SetBranchAddress("track_eta", &trackEta);
            tree->SetBranchAddress("track_nSigmaKaon", &trackNSigmaKaon);
            tree->SetBranchAddress("track_m2", &trackM2);
            cache->cd();
            TH1D *hist[nP];
            for (int b = 0; b < nP; b++)
            {
                hist[b] = new TH1D(Form("nsigma_%s_p%d", sampleTag[s], b), "", 120, -6, 6);
                hist[b]->Sumw2();
            }
            for (Long64_t i = 0; i < tree->GetEntries(); i++)
            {
                tree->GetEntry(i);
                for (size_t j = 0; j < trackPt->size(); j++)
                {
                    double nSigmaKaon = (*trackNSigmaKaon)[j], m2 = (*trackM2)[j];
                    if (std::abs(nSigmaKaon) >= 5) continue;
                    if (m2 <= 0.22 || m2 >= 0.27) continue;
                    double p = (*trackPt)[j] * std::cosh((*trackEta)[j]);
                    int b = (int)std::floor((p - pLow) / pStep);
                    if (p < pLow || b < 0 || b >= nP) continue;
                    hist[b]->Fill(nSigmaKaon);
                }
            }
            cache->cd();
            for (int b = 0; b < nP; b++) hist[b]->Write();
            file->Close();
        }
        cache->Close();
    }

    // ---------------------------------------------------------------------------------
    // Gaussian fits in [-5, 5], as chain step 2
    // ---------------------------------------------------------------------------------
    TFile *cache = TFile::Open(cacheName);
    FILE *out = fopen("pid_tof_samples.txt", "w");
    fprintf(out, "# nSigmaKaon of TOF-identified kaons, 0.22 < m^2 < 0.27 GeV^2/c^4, Gaussian fit in [-5, 5]\n");
    fprintf(out, "# p [GeV/c]     70-80%%: tracks   mean            sigma            60-80%%: tracks   mean            sigma            difference of the means\n");
    TGraphErrors *meanGraph[nSamples], *widthGraph[nSamples];
    TH1D *shape[nSamples];
    double mean[nSamples][nP], meanErr[nSamples][nP], width[nSamples][nP], widthErr[nSamples][nP], tracks[nSamples][nP];
    for (int s = 0; s < nSamples; s++)
    {
        meanGraph[s] = new TGraphErrors();
        widthGraph[s] = new TGraphErrors();
        for (int b = 0; b < nP; b++)
        {
            TH1D *hist = (TH1D *)cache->Get(Form("nsigma_%s_p%d", sampleTag[s], b));
            TF1 *gaus = new TF1(Form("gaus_%d_%d", s, b), "gaus", -5, 5);
            hist->Fit(gaus, "Q0");
            mean[s][b] = gaus->GetParameter(1);
            meanErr[s][b] = gaus->GetParError(1);
            width[s][b] = gaus->GetParameter(2);
            widthErr[s][b] = gaus->GetParError(2);
            tracks[s][b] = hist->GetEntries();
            double centre = pLow + (b + 0.5) * pStep + (s == 0 ? -0.012 : 0.012);
            meanGraph[s]->SetPoint(b, centre, mean[s][b]);
            meanGraph[s]->SetPointError(b, 0, meanErr[s][b]);
            widthGraph[s]->SetPoint(b, centre, width[s][b]);
            widthGraph[s]->SetPointError(b, 0, widthErr[s][b]);
            if (b == 2)
            {
                shape[s] = (TH1D *)hist->Clone(Form("shape_%d", s));
                shape[s]->SetDirectory(0);
                shape[s]->Rebin(2);
                shape[s]->Scale(1.0 / shape[s]->Integral());
            }
        }
    }
    double largestDifference = 0;
    for (int b = 0; b < nP; b++)
    {
        double difference = mean[1][b] - mean[0][b];
        largestDifference = std::max(largestDifference, std::abs(difference));
        fprintf(out, "%.1f - %.1f     %9.0f   %.4f +- %.4f   %.4f +- %.4f   %9.0f   %.4f +- %.4f   %.4f +- %.4f   %+.4f +- %.4f\n", pLow + b * pStep, pLow + (b + 1) * pStep, tracks[0][b],
                mean[0][b], meanErr[0][b], width[0][b], widthErr[0][b], tracks[1][b], mean[1][b], meanErr[1][b], width[1][b], widthErr[1][b], difference, std::hypot(meanErr[0][b], meanErr[1][b]));
    }
    fprintf(out, "largest difference of the fitted means: %.4f (in units of sigma of the kaon band)\n", largestDifference);
    fclose(out);
    cache->Close();
    gROOT->cd();

    for (int s = 0; s < nSamples; s++)
    {
        noteGraph(meanGraph[s], s == 0 ? 0 : 2);
        noteGraph(widthGraph[s], s == 0 ? 0 : 2);
        if (s == 1)
        {
            meanGraph[s]->SetMarkerStyle(24);
            widthGraph[s]->SetMarkerStyle(24);
        }
    }
    const char *kaonLine = "ZDCMB, TOF-identified kaons";
    const char *cutLine = "0.22 < m^{2} < 0.27 GeV^{2}/c^{4}";

    // pid_tof_samples_mean.pdf
    {
        TCanvas *c = noteCanvas("c_tof_mean");
        noteFrame(c, 0.1, -0.5, 1.0, 3.0, "p [GeV/c]", "Fitted mean of n#sigma_{K}");
        TLine *zero = new TLine(0.1, 0, 1.0, 0);
        zero->SetLineColor(noteColor(5));
        zero->SetLineStyle(2);
        zero->SetLineWidth(2);
        zero->Draw();
        meanGraph[0]->Draw("PZ SAME");
        meanGraph[1]->Draw("PZ SAME");
        noteLabel(kaonLine, cutLine);
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(meanGraph[0], sampleLabel[0], "lep");
        legend->AddEntry(meanGraph[1], sampleLabel[1], "lep");
        legend->Draw();
        c->Print("pid_tof_samples_mean.pdf");
    }
    // pid_tof_samples_width.pdf
    {
        TCanvas *c = noteCanvas("c_tof_width");
        noteFrame(c, 0.1, 0.6, 1.0, 1.8, "p [GeV/c]", "Fitted Gaussian width of n#sigma_{K}");
        widthGraph[0]->Draw("PZ SAME");
        widthGraph[1]->Draw("PZ SAME");
        noteLabel(kaonLine, cutLine);
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(widthGraph[0], sampleLabel[0], "lep");
        legend->AddEntry(widthGraph[1], sampleLabel[1], "lep");
        legend->Draw();
        c->Print("pid_tof_samples_width.pdf");
    }
    // pid_tof_samples_shape.pdf
    {
        TCanvas *c = noteCanvas("c_tof_shape");
        c->SetLogy();
        noteFrame(c, -6, 2e-5, 6, 8 * shape[0]->GetMaximum(), "n#sigma_{K}", "Fraction of tracks / 0.2");
        noteHist(shape[0], 0, true);
        noteHist(shape[1], 2, true);
        shape[1]->SetMarkerStyle(24);
        shape[0]->SetMarkerSize(1.0);
        shape[1]->SetMarkerSize(1.0);
        shape[0]->Draw("E1 SAME");
        shape[1]->Draw("E1 SAME");
        noteLabel(kaonLine, cutLine, "0.3 < p < 0.4 GeV/c");
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(shape[0], sampleLabel[0], "lep");
        legend->AddEntry(shape[1], sampleLabel[1], "lep");
        legend->Draw();
        c->Print("pid_tof_samples_shape.pdf");
    }
}
