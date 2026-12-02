// From data_analysis/: root -l -b -q costheta_data.C
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLorentzVector.h"
#include "TParameter.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

void costheta_data()
{
    // Use the same signed bins and beam-axis definition for both samples.
    const char *sample[] = {"coherent", "incoherent"};
    const char *title[] = {"Coherent", "Incoherent"};
    const double kaonMass = 0.493677; // GeV/c^2
    const int bins = 8;

    // Read the reconstructed K+ beam-axis angle and the inputs to the MC selection.
    TFile embed("../mc_analysis/efficiencies/minitree/minitree.root", "READ");
    auto *mc = embed.Get<TTree>("mc");
    if (!mc) return;
    Int_t sampleId, both, sameVertex, vertexTracks, primaryTracks, vertices, stored, east, west, hitsPlus, hitsMinus;
    Float_t eventWeight, genPt, rcPt, rcY, rcMass, rcCos, vx, vy, vz;
    mc->SetBranchStatus("*", 0);
    for (const char *name : {"sample", "w", "mc_pt", "rc_pt", "rc_y", "rc_mass", "rc_costheta",
                             "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim", "n_prim_sum", "n_prim_vertices",
                             "n_stored_vertices", "bbc_east", "bbc_west", "rc_kp_nhits_fit", "rc_km_nhits_fit",
                             "rc_kp_vx", "rc_kp_vy", "rc_kp_vz"})
        mc->SetBranchStatus(name, 1);
    mc->SetBranchAddress("sample", &sampleId);
    mc->SetBranchAddress("w", &eventWeight);
    mc->SetBranchAddress("mc_pt", &genPt);
    mc->SetBranchAddress("rc_pt", &rcPt);
    mc->SetBranchAddress("rc_y", &rcY);
    mc->SetBranchAddress("rc_mass", &rcMass);
    mc->SetBranchAddress("rc_costheta", &rcCos);
    mc->SetBranchAddress("rc_both", &both);
    mc->SetBranchAddress("rc_same_vertex", &sameVertex);
    mc->SetBranchAddress("rc_kp_vtx_nprim", &vertexTracks);
    mc->SetBranchAddress("n_prim_sum", &primaryTracks);
    mc->SetBranchAddress("n_prim_vertices", &vertices);
    mc->SetBranchAddress("n_stored_vertices", &stored);
    mc->SetBranchAddress("bbc_east", &east);
    mc->SetBranchAddress("bbc_west", &west);
    mc->SetBranchAddress("rc_kp_nhits_fit", &hitsPlus);
    mc->SetBranchAddress("rc_km_nhits_fit", &hitsMinus);
    mc->SetBranchAddress("rc_kp_vx", &vx);
    mc->SetBranchAddress("rc_kp_vy", &vy);
    mc->SetBranchAddress("rc_kp_vz", &vz);

    // Select truth-matched reconstructed pairs in the data mass window, without MC PID.
    TH1D *recoMC[2];
    for (int s = 0; s < 2; ++s) {
        recoMC[s] = new TH1D(Form("mc_%s", sample[s]), "", bins, -1, 1);
        recoMC[s]->Sumw2();
    }
    for (Long64_t entry = 0; entry < mc->GetEntries(); ++entry) {
        mc->GetEntry(entry);
        if (!both || !sameVertex || vertexTracks != 2 || primaryTracks != 2 || vertices != stored) continue;
        if (east || west || std::abs(vz + 5) > 45 || std::hypot(vx, vy) > 5) continue;
        if (hitsPlus < 21 || hitsMinus < 21 || std::abs(rcY) >= 0.5 || rcMass <= 1.00 || rcMass >= 1.04) continue;

        // Coherent shape from the rho fit. Incoherent retains its flat generated pT.
        double weight = eventWeight;
        if (sampleId == 0) {
            if (rcPt > 0.1) continue;
            double pt2 = double(genPt) * genPt;
            weight *= genPt * std::exp(-410.6 * pt2) * (1 - 0.914 * std::exp(-pt2 / (2 * 0.02053 * 0.02053)));
        } else if (sampleId != 1 || rcPt <= 0.3 || rcPt >= 0.9) continue;
        recoMC[sampleId]->Fill(rcCos == 1 ? std::nextafter(1., 0.) : double(rcCos), weight);
    }

    // Compare the selected MC with each data sample on its own panel.
    TCanvas canvas("angles", "Reconstructed kaon decay angle", 1080, 480);
    canvas.Divide(2, 1);
    for (int s = 0; s < 2; ++s) {
        // Read the selected unlike-sign pairs and the integrated background ratio.
        TFile input(Form("intime_%s.root", sample[s]), "READ");
        TFile fit(Form("mass_fit_yield/output_2d/%s/yield_2d_%s.root", sample[s], sample[s]), "READ");
        auto *pairs = input.Get<TTree>("uls");
        auto *ratio = fit.Get<TParameter<double>>("R_exppower");
        if (!pairs || !ratio) return;
        Double_t pt[2], eta[2], phi[2], w;
        Int_t charge[2], inWindow;
        for (int k = 0; k < 2; ++k) {
            pairs->SetBranchAddress(Form("kaon%d_pt", k+1), &pt[k]);
            pairs->SetBranchAddress(Form("kaon%d_eta", k+1), &eta[k]);
            pairs->SetBranchAddress(Form("kaon%d_phi", k+1), &phi[k]);
            pairs->SetBranchAddress(Form("kaon%d_charge", k+1), &charge[k]);
        }
        pairs->SetBranchAddress("w", &w);
        pairs->SetBranchAddress("in_window", &inWindow);

        // Fill the window and the rest of the fit range with pileup-weighted pairs.
        TH1D window("window", Form("%s;Reconstructed cos#theta* (K^{+}, beam axis);Weighted pairs / 0.25", title[s]), bins, -1, 1);
        TH1D outside("outside", "", bins, -1, 1);
        window.Sumw2();
        outside.Sumw2();
        for (Long64_t entry = 0; entry < pairs->GetEntries(); ++entry) {
            pairs->GetEntry(entry);
            TLorentzVector kaon[2];
            for (int k = 0; k < 2; ++k)
                kaon[k].SetPtEtaPhiM(pt[k], eta[k], phi[k], kaonMass);
            TLorentzVector pair = kaon[0] + kaon[1];
            TLorentzVector plus = charge[0] > 0 ? kaon[0] : kaon[1];
            plus.Boost(-pair.BoostVector());
            if (inWindow) window.Fill(plus.CosTheta(), w);
            else outside.Fill(plus.CosTheta(), w);
        }

        // Apply the nominal sideband subtraction to each angle bin at fixed R.
        TH1D signal(window);
        signal.SetName("signal");
        signal.Add(&outside, -ratio->GetVal());
        std::printf("%s: window %.4f, signal %.4f\n", sample[s], window.Integral(), signal.Integral());

        // Match the MC area to the subtracted data yield for this shape comparison.
        double mcArea = recoMC[s]->Integral();
        if (mcArea <= 0) return;
        recoMC[s]->Scale(signal.Integral() / mcArea);
        std::printf("%s: scaled MC %.4f\n", sample[s], recoMC[s]->Integral());
        double low = 0, high = std::max(window.GetMaximum(), recoMC[s]->GetMaximum());
        for (int bin = 1; bin <= bins; ++bin) {
            low = std::min(low, signal.GetBinContent(bin) - signal.GetBinError(bin));
            high = std::max(high, signal.GetBinContent(bin) + signal.GetBinError(bin));
        }
        canvas.cd(s+1)->SetLeftMargin(0.13);
        window.SetStats(false);
        window.SetMinimum(low);
        window.SetMaximum(high * 1.48);
        window.SetLineColor(kGray+2);
        window.SetLineWidth(2);
        auto *windowPlot = window.DrawCopy("HIST");
        recoMC[s]->SetLineColor(kRed+1);
        recoMC[s]->SetLineWidth(3);
        auto *mcPlot = recoMC[s]->DrawCopy("HIST SAME");
        signal.SetLineColor(kBlue+2);
        signal.SetMarkerColor(kBlue+2);
        signal.SetMarkerStyle(20);
        auto *signalPlot = signal.DrawCopy("E1 SAME");
        TLegend legend(0.15, 0.70, 0.79, 0.89);
        legend.SetBorderSize(0);
        legend.SetFillStyle(0);
        legend.AddEntry(windowPlot, "Unlike-sign mass window", "l");
        legend.AddEntry(signalPlot, "Background-subtracted", "lep");
        legend.AddEntry(mcPlot, "Reconstructed MC (scaled)", "l");
        legend.DrawClone();
    }

    // Save PDF and PNG together in a fresh output folder.
    TString dir = "costheta_data";
    for (int run = 2; !gSystem->AccessPathName(dir); ++run) dir = Form("costheta_data_%d", run);
    if (gSystem->mkdir(dir) != 0) return;
    canvas.Print(dir + "/costheta_data.pdf");
    canvas.Print(dir + "/costheta_data.png");
}
