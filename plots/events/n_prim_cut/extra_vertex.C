// Run from plots/events/n_prim_cut:  root -l -b -q extra_vertex.C
// rho, TOF-matched (in time): where do the extra primaries of events failing N_prim == 2 come from?
// Coherent (pT < 0.1) and incoherent (0.3 < pT < 0.9), ULS - LS. Outputs, with suffix _coh / _incoh:
//  extra_vertex_tof        extra in-time TOF hits (trigger TofMult - own matches), pass vs fail
//  extra_vertex_tof_prof   mean extra in-time TOF hits vs number of extra primaries
//  extra_vertex_dz         z(other vertex) - z(pair vertex), vs the same-crossing expectation
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

double massMin = 0.6, massMax = 0.95; // GeV/c^2
double yMax = 1.0;
double nSigmaPionMax = 3;
int nHitsMin = 20;
double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm

struct Hists
{
    TH1D *tofPass, *tofFail;              // extra in-time TOF hits
    TH1D *sumN, *sumTof, *sumTof2;        // per extra-primary bin: pairs, sum and sum of squares of extra TOF hits
    TH1D *dz;                             // z(highest-ranked vertex) - z(pair vertex), pair not highest ranked
    TH1D *vzInTime;                       // pair vz, both pions TOF-matched, no vz cut
    double nOne = 0, nTwo = 0;            // pairs with 1 / 2 TOF-matched pions
    double cls[4] = {0, 0, 0, 0};         // pass, fail with extra 1-5, 6-20, > 20
};

Hists book(TString tag)
{
    Hists h;
    h.tofPass = new TH1D("tof_pass_" + tag, ";extra in-time TOF hits (TofMult #minus own matches);fraction of pairs", 23, -2.5, 20.5);
    h.tofFail = (TH1D *)h.tofPass->Clone("tof_fail_" + tag);
    const int nb = 11;
    double edges[nb + 1] = {-0.5, 0.5, 2.5, 3.5, 5.5, 7.5, 10.5, 15.5, 20.5, 30.5, 50.5, 100.5};
    h.sumN = new TH1D("sum_n_" + tag, "", nb, edges);
    h.sumTof = (TH1D *)h.sumN->Clone("sum_tof_" + tag);
    h.sumTof2 = (TH1D *)h.sumN->Clone("sum_tof2_" + tag);
    h.dz = new TH1D("dz_" + tag, ";z(highest-ranked vertex) #minus z(pair vertex) [cm];pairs / 10 cm", 50, -250, 250);
    h.vzInTime = new TH1D("vz_in_time_" + tag, "", 250, -250, 250);
    return h;
}

// sel 0: coherent pT < 0.1; sel 1: incoherent 0.3 < pT < 0.9
void fill(TTree *tree, TString p, int sel, Hists &h)
{
    Double_t pt = 0, y = 0, mass = 0, vx = 0, vy = 0, vz = 0, nsp1 = 0, nsp2 = 0, eventVz = 0;
    UShort_t bbcEast = 0, bbcWest = 0, nhits1 = 0, nhits2 = 0, highest = 0, tofMult = 0;
    UInt_t nPrimary = 0;
    Int_t nTofMatched = 0;
    tree->SetBranchStatus("*", 0);
    const char *branches[] = {"_phi_pt", "_phi_rapidity", "_phi_mass", "_phi_vx", "_phi_vy", "_phi_vz",
                              "_kaon1_nsigma_pion", "_kaon2_nsigma_pion", "_kaon1_nhits", "_kaon2_nhits",
                              "_pair_BBC_Veto_East", "_pair_BBC_Veto_West", "_pair_event_n_primary_tracks",
                              "_pair_n_tof_matched", "_pair_is_highest_ranking", "_pair_event_vz", "_pair_TofMult"};
    for (const char *b : branches) tree->SetBranchStatus(p + b, 1);
    tree->SetBranchAddress(p + "_phi_pt", &pt);
    tree->SetBranchAddress(p + "_phi_rapidity", &y);
    tree->SetBranchAddress(p + "_phi_mass", &mass);
    tree->SetBranchAddress(p + "_phi_vx", &vx);
    tree->SetBranchAddress(p + "_phi_vy", &vy);
    tree->SetBranchAddress(p + "_phi_vz", &vz);
    tree->SetBranchAddress(p + "_kaon1_nsigma_pion", &nsp1);
    tree->SetBranchAddress(p + "_kaon2_nsigma_pion", &nsp2);
    tree->SetBranchAddress(p + "_kaon1_nhits", &nhits1);
    tree->SetBranchAddress(p + "_kaon2_nhits", &nhits2);
    tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress(p + "_pair_n_tof_matched", &nTofMatched);
    tree->SetBranchAddress(p + "_pair_is_highest_ranking", &highest);
    tree->SetBranchAddress(p + "_pair_event_vz", &eventVz);
    tree->SetBranchAddress(p + "_pair_TofMult", &tofMult);

    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        if (bbcEast != 0 || bbcWest != 0) continue;
        if (std::hypot(vx, vy) > vrMax) continue;
        if (nhits1 < nHitsMin || nhits2 < nHitsMin) continue;
        if (std::abs(nsp1) >= nSigmaPionMax || std::abs(nsp2) >= nSigmaPionMax) continue;
        if (mass <= massMin || mass >= massMax || std::abs(y) >= yMax) continue;
        if (sel == 0 && pt >= 0.1) continue;
        if (sel == 1 && !(pt > 0.3 && pt < 0.9)) continue;
        if (nTofMatched == 2) h.vzInTime->Fill(vz);
        if (std::abs(vz - vzCentre) > vzHalfWidth || nTofMatched < 1) continue;

        if (nTofMatched == 1) h.nOne++;
        else h.nTwo++;
        int extra = (int)nPrimary - 2;
        int extraTof = (int)tofMult - nTofMatched;
        if (extra == 0) h.tofPass->Fill(extraTof);
        else h.tofFail->Fill(extraTof);
        h.sumN->Fill(extra);
        h.sumTof->Fill(extra, extraTof);
        h.sumTof2->Fill(extra, extraTof * extraTof);
        if (extra > 0 && !highest) h.dz->Fill(eventVz - vz);
        h.cls[extra <= 0 ? 0 : (extra <= 5 ? 1 : (extra <= 20 ? 2 : 3))]++;
    }
}

void subtract(Hists &u, const Hists &l)
{
    u.tofPass->Add(l.tofPass, -1);
    u.tofFail->Add(l.tofFail, -1);
    u.sumN->Add(l.sumN, -1);
    u.sumTof->Add(l.sumTof, -1);
    u.sumTof2->Add(l.sumTof2, -1);
    u.dz->Add(l.dz, -1);
    u.nOne -= l.nOne;
    u.nTwo -= l.nTwo;
    for (int k = 0; k < 4; k++) u.cls[k] -= l.cls[k];
}

void draw(Hists &h, const Hists &coh, int sel, TString tag)
{
    const char *selText[2] = {"coherent #rho^{0} #rightarrow #pi^{+}#pi^{-}: p_{T} < 0.1 GeV/c",
                              "incoherent #rho^{0} #rightarrow #pi^{+}#pi^{-}: 0.3 < p_{T} < 0.9 GeV/c"};
    TString line1 = Form("%s, %.2f < M < %.2f GeV/c^{2}, |y| < %.0f, |n#sigma_{#pi}| < %.0f, nhits #geq %d",
                         selText[sel], massMin, massMax, yMax, nSigmaPionMax, nHitsMin);
    TString line2 = Form("BBC veto, |v_{z}+5| #leq %.0f cm, v_{r} #leq %.0f cm, #geq 1 TOF-matched pion (in time), ULS #minus LS",
                         vzHalfWidth, vrMax);

    // Per-track TOF matching of in-time pions: with independent matching, N2/(N1+N2) = eps/(2-eps).
    double r = h.nTwo / (h.nOne + h.nTwo);
    double epsTof = 2 * r / (1 + r);

    // Fractions with <= 1 extra hit (underflow included) and >= 5 (overflow included).
    int nb = h.tofPass->GetNbinsX(), bin1 = h.tofPass->FindBin(1), bin5 = h.tofPass->FindBin(5);
    double fracPass = h.tofPass->Integral(0, bin1) / h.tofPass->Integral(0, nb + 1);
    double fracFail = h.tofFail->Integral(0, bin1) / h.tofFail->Integral(0, nb + 1);
    double highPass = h.tofPass->Integral(bin5, nb + 1) / h.tofPass->Integral(0, nb + 1);
    double highFail = h.tofFail->Integral(bin5, nb + 1) / h.tofFail->Integral(0, nb + 1);
    double nPass = h.tofPass->Integral(0, nb + 1), nFail = h.tofFail->Integral(0, nb + 1);

    // Same-crossing expectation: z2 - z1, z2 from the in-time shape, z1 from it inside the vz cut.
    // The luminous region is the same for both selections; take it from coherent (pure).
    TH1D *dzSame = (TH1D *)h.dz->Clone("dz_same_" + tag);
    dzSame->Reset();
    for (int a = 1; a <= coh.vzInTime->GetNbinsX(); a++)
        for (int b = 1; b <= coh.vzInTime->GetNbinsX(); b++)
        {
            double z1 = coh.vzInTime->GetBinCenter(a), z2 = coh.vzInTime->GetBinCenter(b);
            if (std::abs(z1 - vzCentre) > vzHalfWidth) continue;
            dzSame->Fill(z2 - z1, coh.vzInTime->GetBinContent(a) * coh.vzInTime->GetBinContent(b));
        }
    dzSame->Scale(h.dz->Integral() / dzSame->Integral());

    double n = h.cls[0] + h.cls[1] + h.cls[2] + h.cls[3];
    printf("\n[%s] pass %.0f, fail %.0f, f_loss %.3f; by extra primaries 1-5 %.3f, 6-20 %.3f, >20 %.3f\n", tag.Data(), nPass, nFail,
           nFail / (nPass + nFail), h.cls[1] / n, h.cls[2] / n, h.cls[3] / n);
    printf("[%s] extra TOF hits <= 1: pass %.3f, fail %.3f; >= 5: pass %.4f, fail %.4f; eps_TOF %.3f\n", tag.Data(), fracPass, fracFail,
           highPass, highFail, epsTof);
    printf("[%s] dz: %.0f pairs, rms %.0f cm; same-crossing rms %.0f cm\n", tag.Data(), h.dz->Integral(), h.dz->GetRMS(), dzSame->GetRMS());

    gStyle->SetOptStat(0);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.03);

    // 1. Extra in-time TOF hits, pass vs fail.
    TH1D *pass = (TH1D *)h.tofPass->Clone("tof_pass_norm_" + tag);
    TH1D *fail = (TH1D *)h.tofFail->Clone("tof_fail_norm_" + tag);
    pass->Scale(1. / nPass);
    fail->Scale(1. / nFail);
    TCanvas *cTof = new TCanvas("c_tof_" + tag, "", 800, 650);
    cTof->SetTopMargin(0.16);
    cTof->SetLogy();
    pass->SetLineColor(kBlack);
    pass->SetLineWidth(2);
    fail->SetLineColor(kRed + 1);
    fail->SetLineWidth(2);
    pass->SetMinimum(1e-5);
    pass->SetMaximum(5);
    pass->Draw("HIST");
    fail->Draw("HIST SAME");
    TLegend *legTof = new TLegend(0.40, 0.62, 0.88, 0.80);
    legTof->SetBorderSize(0);
    legTof->SetFillStyle(0);
    legTof->AddEntry(pass, Form("pass N_{prim} = 2 (%.0f pairs)", nPass), "l");
    legTof->AddEntry(fail, Form("fail N_{prim} = 2 (%.0f pairs)", nFail), "l");
    legTof->Draw();
    text.DrawLatex(0.10, 0.93, line1);
    text.DrawLatex(0.10, 0.885, line2);
    text.DrawLatex(0.42, 0.57, Form("extra hits #leq 1: pass %.1f%%, fail %.1f%%", 100 * fracPass, 100 * fracFail));
    text.DrawLatex(0.42, 0.52, Form("extra hits #geq 5: pass %.2f%%, fail %.2f%%", 100 * highPass, 100 * highFail));
    cTof->Print("extra_vertex_tof_" + tag + ".pdf");

    // 2. Mean extra in-time TOF hits vs number of extra primaries, with the in-time expectation.
    TH1D *mean = (TH1D *)h.sumN->Clone("mean_tof_" + tag);
    for (int b = 1; b <= mean->GetNbinsX(); b++)
    {
        double nb_ = h.sumN->GetBinContent(b);
        if (nb_ < 10) { mean->SetBinContent(b, -99); mean->SetBinError(b, 0); continue; }
        double m = h.sumTof->GetBinContent(b) / nb_;
        double var = std::max(h.sumTof2->GetBinContent(b) / nb_ - m * m, 0.);
        mean->SetBinContent(b, m);
        mean->SetBinError(b, std::sqrt(var / nb_));
    }
    TCanvas *cProf = new TCanvas("c_prof_" + tag, "", 800, 650);
    cProf->SetTopMargin(0.16);
    TH1F *frame = cProf->DrawFrame(0, -1, 100, 40);
    frame->SetTitle(";extra primaries in the event (N_{prim} #minus 2);mean extra in-time TOF hits");
    mean->SetMarkerStyle(20);
    mean->SetMarkerColor(kRed + 1);
    mean->SetLineColor(kRed + 1);
    mean->Draw("E1 SAME");
    TF1 *inTime = new TF1("in_time_" + tag, "[0]*x", 0, 100);
    inTime->SetParameter(0, epsTof);
    inTime->SetLineColor(kBlack);
    inTime->SetLineStyle(2);
    inTime->Draw("SAME");
    TLegend *legProf = new TLegend(0.14, 0.64, 0.80, 0.80);
    legProf->SetBorderSize(0);
    legProf->SetFillStyle(0);
    legProf->AddEntry(mean, "data", "lp");
    legProf->AddEntry(inTime, Form("if in time: #varepsilon_{TOF} #times extra primaries, #varepsilon_{TOF} = %.2f", epsTof), "l");
    legProf->Draw();
    text.DrawLatex(0.10, 0.93, line1);
    text.DrawLatex(0.10, 0.885, line2);
    text.DrawLatex(0.16, 0.59, "#varepsilon_{TOF}: TOF match per #rho pion = 2r/(1+r), r = N_{2 matched}/N_{#geq1 matched}");
    cProf->Print("extra_vertex_tof_prof_" + tag + ".pdf");

    // 3. z of the other vertex relative to the pair vertex.
    TCanvas *cDz = new TCanvas("c_dz_" + tag, "", 800, 650);
    cDz->SetTopMargin(0.16);
    h.dz->SetMarkerStyle(20);
    h.dz->SetMarkerColor(kRed + 1);
    h.dz->SetLineColor(kRed + 1);
    dzSame->SetLineColor(kBlack);
    dzSame->SetLineStyle(2);
    dzSame->SetLineWidth(2);
    h.dz->SetMinimum(0);
    h.dz->SetMaximum(1.5 * std::max(h.dz->GetMaximum(), dzSame->GetMaximum()));
    h.dz->Draw("E1");
    dzSame->Draw("HIST SAME");
    TLegend *legDz = new TLegend(0.14, 0.64, 0.88, 0.80);
    legDz->SetBorderSize(0);
    legDz->SetFillStyle(0);
    legDz->AddEntry(h.dz, Form("fail N_{prim} = 2, pair vertex not highest ranked (%.0f pairs)", h.dz->Integral()), "lp");
    legDz->AddEntry(dzSame, "another collision in the same crossing (same area)", "l");
    legDz->Draw();
    text.DrawLatex(0.10, 0.93, line1);
    text.DrawLatex(0.10, 0.885, line2);
    text.DrawLatex(0.16, 0.59, "same crossing: z_{2} #minus z_{1}, both from the in-time v_{z} shape (coherent, 2 TOF-matched pions)");
    cDz->Print("extra_vertex_dz_" + tag + ".pdf");
}

void extra_vertex(TString input_file = "../../../data/rho-pipi-mudst-pileup.root")
{
    TFile *file = TFile::Open(input_file, "READ");
    TTree *uls = (TTree *)file->Get("uls_data");
    TTree *ls = (TTree *)file->Get("ls_data");
    const char *tags[2] = {"coh", "incoh"};
    Hists h[2];
    for (int sel = 0; sel < 2; sel++)
    {
        h[sel] = book(tags[sel]);
        Hists l = book(TString(tags[sel]) + "_ls");
        fill(uls, "uls", sel, h[sel]);
        fill(ls, "ls", sel, l);
        subtract(h[sel], l);
    }
    for (int sel = 0; sel < 2; sel++) draw(h[sel], h[0], sel, tags[sel]);
}
