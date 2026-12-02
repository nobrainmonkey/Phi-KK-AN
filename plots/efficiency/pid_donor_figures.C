// Run from plots/efficiency/:   root -l -b -q pid_donor_figures.C
//
// THE DONORS OF THE PID MAP, AND THE NON-KAONS REMOVED FROM THEM (chain step 12 of the incoherent analysis).
// Donors are TOF-identified kaons of 60-80% central hadronic Au+Au: 0.22 < m^2 < 0.28 GeV^2/c^4, nhits >= 20,
// p < 1 GeV/c. The TOF sample contains wrongly matched tracks, mostly pions. Step 12 removes them where they
// cannot be confused with a kaon:
//     p < 0.50 GeV/c:  |nSigmaPion| < 3             (a kaon is far above the pion band there)
//     p < 0.35 GeV/c:  corrected nSigmaKaon < -6    (far below the kaon band)
// This macro draws the dE/dx response of all donor candidates BEFORE the removal, with the two removal regions.
//
// Writes, in this folder:
//   pid_donor_nsigma_pion.pdf   nSigmaPion against momentum of the donor candidates, with the region removed below 0.50 GeV/c
//   pid_donor_nsigma_kaon.pdf   corrected nSigmaKaon against momentum, with the region removed below 0.35 GeV/c
//   pid_donor_figures.root      the two histograms (made once; delete the file to refill)
//   pid_donor_figures.txt       the counts
//
// Reads   ../../data/kaon_mudst_an.root                                                 tree KaonTree
//         ../../results/incoherent/output/nominal/nsigma_kaon_shift/nsigma_kaon_shift.root   hMeanNSigmaKaon
#include "../NoteStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TBox.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <vector>

void pid_donor_figures()
{
    setNoteStyle();
    const double m2Min = 0.22, m2Max = 0.28; // GeV^2/c^4
    const int nHitsMin = 20;
    const double pMax = 1.0;                 // GeV/c
    const double pionCutPMax = 0.50, pionCutNSigma = 3;
    const double kaonCutPMax = 0.35, kaonCutNSigma = -6;

    TString cacheName = "pid_donor_figures.root";
    if (gSystem->AccessPathName(cacheName)) // true: the file does not exist
    {
        TFile *shiftFile = TFile::Open("../../results/incoherent/output/nominal/nsigma_kaon_shift/nsigma_kaon_shift.root");
        TH1D *shift = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
        double shiftPMin = shift->GetBinCenter(1), shiftPMax = shift->GetBinCenter(shift->GetNbinsX());
        TFile *file = TFile::Open("../../data/kaon_mudst_an.root");
        TTree *tree = (TTree *)file->Get("KaonTree");
        std::vector<double> *trackPt = 0, *trackEta = 0, *trackM2 = 0, *trackNSigmaKaon = 0, *trackNSigmaPion = 0;
        std::vector<unsigned short> *trackNHits = 0;
        tree->SetBranchStatus("*", 0);
        tree->SetBranchStatus("track_pt", 1);
        tree->SetBranchStatus("track_eta", 1);
        tree->SetBranchStatus("track_m2", 1);
        tree->SetBranchStatus("track_nSigmaKaon", 1);
        tree->SetBranchStatus("track_nSigmaPion", 1);
        tree->SetBranchStatus("track_nHits", 1);
        tree->SetBranchAddress("track_pt", &trackPt);
        tree->SetBranchAddress("track_eta", &trackEta);
        tree->SetBranchAddress("track_m2", &trackM2);
        tree->SetBranchAddress("track_nSigmaKaon", &trackNSigmaKaon);
        tree->SetBranchAddress("track_nSigmaPion", &trackNSigmaPion);
        tree->SetBranchAddress("track_nHits", &trackNHits);
        TFile *cache = new TFile(cacheName, "RECREATE");
        // the y ranges extend above the data: the empty part holds the label
        TH2D *pion = new TH2D("nsigma_pion", "", 90, 0.1, 1.0, 220, -10, 45);
        TH2D *kaon = new TH2D("nsigma_kaon", "", 90, 0.1, 1.0, 200, -20, 30);
        TH1D *counts = new TH1D("counts", "", 4, 0, 4); // all candidates, removed by the pion cut, removed by the kaon cut only, kept
        for (Long64_t event = 0; event < tree->GetEntries(); event++)
        {
            tree->GetEntry(event);
            for (unsigned int i = 0; i < trackPt->size(); i++)
            {
                if ((*trackM2)[i] <= m2Min || (*trackM2)[i] >= m2Max) continue;
                if ((*trackNHits)[i] < nHitsMin) continue;
                double p = (*trackPt)[i] * std::cosh((*trackEta)[i]);
                if (p >= pMax) continue;
                double shiftP = p;
                if (shiftP < shiftPMin) shiftP = shiftPMin;
                if (shiftP > shiftPMax) shiftP = shiftPMax;
                double correctedKaon = (*trackNSigmaKaon)[i] - shift->Interpolate(shiftP);
                double nSigmaPion = (*trackNSigmaPion)[i];
                if (nSigmaPion < 28) pion->Fill(p, nSigmaPion);       // drawn up to 28, the rest of the axis is for the label
                if (correctedKaon < 15) kaon->Fill(p, correctedKaon); // drawn up to 15
                counts->Fill(0.5);
                bool removedPion = p < pionCutPMax && std::abs(nSigmaPion) < pionCutNSigma;
                bool removedKaon = p < kaonCutPMax && correctedKaon < kaonCutNSigma;
                if (removedPion) counts->Fill(1.5);
                else if (removedKaon) counts->Fill(2.5);
                else counts->Fill(3.5);
            }
        }
        cache->cd();
        pion->Write();
        kaon->Write();
        counts->Write();
        cache->Close();
        file->Close();
        shiftFile->Close();
    }

    TFile *cache = TFile::Open(cacheName);
    TH2D *pion = (TH2D *)cache->Get("nsigma_pion");
    TH2D *kaon = (TH2D *)cache->Get("nsigma_kaon");
    TH1D *counts = (TH1D *)cache->Get("counts");
    pion->SetDirectory(0);
    kaon->SetDirectory(0);
    FILE *out = fopen("pid_donor_figures.txt", "w");
    fprintf(out, "TOF kaon candidates (0.22 < m^2 < 0.28, nhits >= 20, p < 1 GeV/c): %.0f\n", counts->GetBinContent(1));
    fprintf(out, "removed with |nSigmaPion| < 3 at p < 0.50 GeV/c: %.0f; removed in addition with corrected nSigmaKaon < -6 at p < 0.35 GeV/c: %.0f; kept: %.0f\n", counts->GetBinContent(2),
            counts->GetBinContent(3), counts->GetBinContent(4));
    fprintf(out, "(the chain counts tracks without dE/dx among the donors; they fall outside the drawn ranges)\n");
    fclose(out);
    cache->Close();
    gROOT->cd();

    const char *line = "ZDCMB, 60#minus80%, TOF-identified kaons";
    // pid_donor_nsigma_pion.pdf
    {
        TCanvas *c = noteCanvas("c_donor_pion", true);
        c->SetLogz();
        noteHist2D(pion);
        pion->GetXaxis()->SetTitle("p [GeV/c]");
        pion->GetYaxis()->SetTitle("n#sigma_{#pi}");
        pion->GetZaxis()->SetTitle("Tracks");
        pion->GetZaxis()->SetTitleOffset(1.1);
        pion->Draw("COLZ");
        TBox *removed = new TBox(0.1, -pionCutNSigma, pionCutPMax, pionCutNSigma);
        removed->SetFillStyle(0);
        removed->SetLineColor(noteColor(1));
        removed->SetLineWidth(3);
        removed->Draw();
        noteLabel(line);
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051, 0.83, 0.925);
        legend->AddEntry(removed, "removed as non-kaons", "l");
        legend->Draw();
        c->Print("pid_donor_nsigma_pion.pdf");
    }
    // pid_donor_nsigma_kaon.pdf
    {
        TCanvas *c = noteCanvas("c_donor_kaon", true);
        c->SetLogz();
        noteHist2D(kaon);
        kaon->GetXaxis()->SetTitle("p [GeV/c]");
        kaon->GetYaxis()->SetTitle("n#sigma_{K}^{corr}");
        kaon->GetZaxis()->SetTitle("Tracks");
        kaon->GetZaxis()->SetTitleOffset(1.1);
        kaon->Draw("COLZ");
        TBox *removed = new TBox(0.1, -20, kaonCutPMax, kaonCutNSigma);
        removed->SetFillStyle(0);
        removed->SetLineColor(noteColor(1));
        removed->SetLineWidth(3);
        removed->Draw();
        noteLabel(line);
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051, 0.83, 0.925);
        legend->AddEntry(removed, "removed as non-kaons", "l");
        legend->Draw();
        c->Print("pid_donor_nsigma_kaon.pdf");
    }
}
