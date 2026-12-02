// Run from mc_analysis/efficiencies/minitree/:
//     root -l -b -q check_costheta.C                       reads minitree.root
//     root -l -b -q 'check_costheta.C("minitree_test.root")'
// -> check_costheta.pdf
//
// Check of the decay-angle convention of the minitree. The MC is generated with
//     dN/dcos(theta) = 3/4 (1 - cos^2 theta),
// theta = angle of a kaon against the fixed z axis, in the phi rest frame.
// mc_costheta (K+ in the pair rest frame, against z) must follow this in every pT and y range.
// Each panel is fitted with  N * 3/4 * [(1 - r) + (3r - 1) cos^2 theta];  generated: r = 0.
//
// For contrast, the helicity-frame angle (K+ against the direction of the pair) is drawn
// dashed. It is NOT what is generated, and differs from the z-axis angle when the pair
// moves across z (large pT).
//
// Generated events only, no weight (the event weight does not depend on the decay angle).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TLorentzVector.h"
#include "TVector3.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void check_costheta(const char *input = "minitree.root")
{
    const double kaonMass = 0.493677; // GeV/c^2

    TFile *file = TFile::Open(input);
    TTree *tree = (TTree *)file->Get("mc");

    Int_t sample;
    Float_t mcPt, mcY, mcCosTheta;
    Float_t kpPt, kpEta, kpPhi, kmPt, kmEta, kmPhi;
    tree->SetBranchStatus("*", 0); // read only the branches used below
    tree->SetBranchStatus("sample", 1);
    tree->SetBranchStatus("mc_pt", 1);
    tree->SetBranchStatus("mc_y", 1);
    tree->SetBranchStatus("mc_costheta", 1);
    tree->SetBranchStatus("mc_kp_pt", 1);
    tree->SetBranchStatus("mc_kp_eta", 1);
    tree->SetBranchStatus("mc_kp_phi", 1);
    tree->SetBranchStatus("mc_km_pt", 1);
    tree->SetBranchStatus("mc_km_eta", 1);
    tree->SetBranchStatus("mc_km_phi", 1);
    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_costheta", &mcCosTheta);
    tree->SetBranchAddress("mc_kp_pt", &kpPt);
    tree->SetBranchAddress("mc_kp_eta", &kpEta);
    tree->SetBranchAddress("mc_kp_phi", &kpPhi);
    tree->SetBranchAddress("mc_km_pt", &kmPt);
    tree->SetBranchAddress("mc_km_eta", &kmEta);
    tree->SetBranchAddress("mc_km_phi", &kmPhi);

    // ---------------------------------------------------------------------------------
    // Four selections of generated pairs
    // ---------------------------------------------------------------------------------
    const int nPanels = 4;
    const char *panelTitle[nPanels] = {"sample 0 (p_{T} 0-0.15), all", "sample 1 (p_{T} 0-1), all", "sample 1, p_{T} > 0.6 GeV/c",
                                       "sample 1, p_{T} > 0.6 GeV/c, |y| > 0.3"};
    TH1D *zAxis[nPanels];    // mc_costheta of the minitree
    TH1D *helicity[nPanels]; // K+ against the pair direction
    for (int p = 0; p < nPanels; p++)
    {
        zAxis[p] = new TH1D(Form("z_axis_%d", p), ";generated cos#theta;pairs", 40, -1, 1);
        helicity[p] = new TH1D(Form("helicity_%d", p), ";generated cos#theta;pairs", 40, -1, 1);
        zAxis[p]->Sumw2();
        helicity[p]->Sumw2();
    }

    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);

        // Helicity-frame angle, for contrast: K+ in the pair rest frame against the pair direction.
        TLorentzVector plus, minus;
        plus.SetPtEtaPhiM(kpPt, kpEta, kpPhi, kaonMass);
        minus.SetPtEtaPhiM(kmPt, kmEta, kmPhi, kaonMass);
        TLorentzVector pair = plus + minus;
        TVector3 pairDirection = pair.Vect().Unit();
        plus.Boost(-pair.BoostVector());
        double cosHelicity = plus.Vect().Unit().Dot(pairDirection);

        bool inPanel[nPanels];
        inPanel[0] = sample == 0;
        inPanel[1] = sample == 1;
        inPanel[2] = sample == 1 && mcPt > 0.6;
        inPanel[3] = sample == 1 && mcPt > 0.6 && std::abs(mcY) > 0.3;
        for (int p = 0; p < nPanels; p++)
        {
            if (!inPanel[p]) continue;
            zAxis[p]->Fill(mcCosTheta);
            helicity[p]->Fill(cosHelicity);
        }
    }

    // ---------------------------------------------------------------------------------
    // Fit and plot
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1200, 1000);
    canvas->Divide(2, 2);
    for (int p = 0; p < nPanels; p++)
    {
        canvas->cd(p + 1);
        gPad->SetTopMargin(0.10);
        gPad->SetLeftMargin(0.13);

        // N * 3/4 * [(1 - r) + (3r - 1) c^2] * bin width; [0] = N (pairs), [1] = r
        TF1 *shape = new TF1(Form("shape_%d", p), "[0]*0.75*((1-[1])+(3*[1]-1)*x*x)*0.05", -1, 1);
        shape->SetParameters(zAxis[p]->Integral(), 0);
        shape->SetLineColor(kRed);
        zAxis[p]->Fit(shape, "Q0");

        zAxis[p]->SetMarkerStyle(20);
        zAxis[p]->SetMarkerSize(0.6);
        zAxis[p]->SetLineColor(kBlack);
        zAxis[p]->SetMinimum(0);
        zAxis[p]->SetMaximum(1.45 * zAxis[p]->GetMaximum());
        zAxis[p]->Draw("E");
        shape->Draw("SAME");
        helicity[p]->SetLineColor(kBlue);
        helicity[p]->SetLineStyle(2);
        helicity[p]->Draw("HIST SAME");

        TLegend *legend = new TLegend(0.16, 0.74, 0.88, 0.89);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(zAxis[p], "mc_costheta: K^{+} against the z axis", "lp");
        legend->AddEntry(shape, Form("fit: r = %.4f #pm %.4f, #chi^{2}/ndf = %.0f/%d", shape->GetParameter(1), shape->GetParError(1),
                                     shape->GetChisquare(), shape->GetNDF()),
                         "l");
        legend->AddEntry(helicity[p], "helicity frame: K^{+} against the pair direction", "l");
        legend->Draw();
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        text.DrawLatex(0.13, 0.92, panelTitle[p]);

        printf("%-40s %8.0f pairs, r = %7.4f +- %.4f, chi2/ndf = %.1f/%d\n", panelTitle[p], zAxis[p]->Integral(), shape->GetParameter(1),
               shape->GetParError(1), shape->GetChisquare(), shape->GetNDF());
    }
    canvas->Print("check_costheta.pdf");
    canvas->Print("check_costheta.png");
}
