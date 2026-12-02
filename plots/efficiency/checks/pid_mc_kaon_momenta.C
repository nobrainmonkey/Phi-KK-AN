// Check (read-only): selected incoherent embedded pairs as in step16 (nominal cuts, event and pT weights,
// pid_p), and the kaon momenta: fraction of pairs that take P from the closest filled box (a kaon below
// 0.17 GeV/c or at/above 1 GeV/c), fraction of kaons above 0.5 GeV/c, and the contamination estimate
// sum over kaons above 0.5 GeV/c of 1100 / donors(box).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

void pid_mc_kaon_momenta()
{
    const char *base = "../../../results/incoherent/";
    // nominal incoherent cuts (cuts.h)
    const double vzCentre = -5, vzHalf = 45, vrMax = 5, yMax = 0.5, ptMin = 0.3, ptMax = 0.9, mLow = 1.00, mHigh = 1.04;
    const int nHitsFitMin = 21; // data nhits >= 20
    TFile *wf = TFile::Open(Form("%soutput/nominal/mc_event_weights/mc_event_weights.root", base));
    TH2D *runZdcWeight = (TH2D *)wf->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)wf->Get("w_vz");
    TFile *sf = TFile::Open(Form("%soutput/nominal/pt_shape/pt_shape.root", base));
    double b = ((TParameter<double> *)sf->Get("best_b"))->GetVal();
    TFile *pf = TFile::Open(Form("%soutput/nominal/pid_map/pid_map.root", base));
    TH1D *donors = (TH1D *)pf->Get("donorsHist");
    printf("best_b = %.3f, donors hist %p (%d bins, %.2f-%.2f)\n", b, donors, donors ? donors->GetNbinsX() : 0, donors ? donors->GetXaxis()->GetXmin() : 0, donors ? donors->GetXaxis()->GetXmax() : 0);

    TFile *file = TFile::Open(Form("%soutput/mc_minitree/minitree.root", base));
    TTree *tree = (TTree *)file->Get("mc");
    tree->AddFriend("pid", Form("%soutput/nominal/pid_mc_weight/pid_friend.root", base));
    Int_t run, bbcEast, bbcWest, nPrimVertices, nStoredVertices, nPrimSum, rcBoth, rcSameVertex, kpVtxNPrim, kpNHitsFit, kmNHitsFit;
    Float_t zdcRate, mcVz, mcPt, mcY, kpVx, kpVy, kpVz, rcMass, rcPt, rcY, kpPt, kpEta, kmPt, kmEta, pidP;
    tree->SetBranchStatus("*", 0);
    const char *names[] = {"run", "zdc_rate", "mc_vz", "mc_pt", "mc_y", "bbc_east", "bbc_west", "n_prim_vertices", "n_stored_vertices", "n_prim_sum", "rc_both",
                           "rc_same_vertex", "rc_kp_vtx_nprim", "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_mass", "rc_pt", "rc_y",
                           "rc_kp_pt", "rc_kp_eta", "rc_km_pt", "rc_km_eta", "pid_p"};
    for (auto n : names) tree->SetBranchStatus(n, 1);
    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);
    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &kpVtxNPrim);
    tree->SetBranchAddress("rc_kp_nhits_fit", &kpNHitsFit);
    tree->SetBranchAddress("rc_km_nhits_fit", &kmNHitsFit);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    tree->SetBranchAddress("rc_kp_pt", &kpPt);
    tree->SetBranchAddress("rc_kp_eta", &kpEta);
    tree->SetBranchAddress("rc_km_pt", &kmPt);
    tree->SetBranchAddress("rc_km_eta", &kmEta);
    tree->SetBranchAddress("pid_p", &pidP);

    double sumKaonsHi = 0, sumPairsHi = 0, sumPHi = 0, sumW = 0, sumWPid = 0, sumClosest = 0, sumLow = 0, sumHigh = 0, sumKaons = 0, sumKaonsAbove = 0, sumPairsAbove = 0, sumContam = 0;
    long nSel = 0;
    Long64_t n = tree->GetEntries();
    for (Long64_t i = 0; i < n; i++)
    {
        tree->GetEntry(i);
        if (rcBoth != 1) continue;
        double wRunZdc = 0;
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double w = wRunZdc * vzWeight->Interpolate(mcVz);
        if (w == 0) continue;
        w *= mcPt * std::exp(-b * mcPt * mcPt); // pT weight (constant normalisation dropped: fractions only)
        if (rcSameVertex != 1 || kpVtxNPrim != 2) continue;
        if (!(nPrimSum == 2 && nPrimVertices == nStoredVertices)) continue;
        if (bbcEast != 0 && bbcWest != 0) continue; // both-sides veto
        if (kpNHitsFit < nHitsFitMin || kmNHitsFit < nHitsFitMin) continue;
        if (std::abs(kpVz - vzCentre) > vzHalf || std::hypot(kpVx, kpVy) > vrMax) continue;
        if (std::abs(rcY) >= yMax || rcMass <= mLow || rcMass >= mHigh || rcPt <= ptMin || rcPt >= ptMax) continue;
        nSel++;
        double p[2] = {kpPt * std::cosh(kpEta), kmPt * std::cosh(kmEta)};
        sumW += w;
        sumWPid += w * pidP;
        bool low = p[0] < 0.17 || p[1] < 0.17, high = p[0] >= 1.0 || p[1] >= 1.0;
        if (low || high) sumClosest += w;
        if (low) sumLow += w;
        if (high) sumHigh += w;
        bool anyAbove = false, anyHi = false;
        double contam = 0;
        for (int k = 0; k < 2; k++)
        {
            sumKaons += w;
            if (p[k] >= 0.64) sumKaonsHi += w, anyHi = true;
            if (p[k] > 0.5)
            {
                sumKaonsAbove += w;
                anyAbove = true;
                int bin = donors->FindBin(std::min(p[k], 0.9999));
                double d = donors->GetBinContent(bin);
                if (d > 0) contam += 1100. / d;
            }
        }
        if (anyAbove) sumPairsAbove += w;
        if (anyHi) sumPairsHi += w, sumPHi += w * pidP;
        sumContam += w * contam;
    }
    printf("selected pairs %ld (raw), eps_PID = %.4f\n", nSel, sumWPid / sumW);
    printf("pairs with a kaon below 0.17 or at/above 1 GeV/c (closest box): %.5f (below 0.17: %.5f, above 1: %.5f)\n", sumClosest / sumW, sumLow / sumW, sumHigh / sumW);
    printf("kaons above 0.5 GeV/c: %.4f of the kaons; pairs with at least one: %.4f\n", sumKaonsAbove / sumKaons, sumPairsAbove / sumW);
    printf("kaons at or above 0.64: %.5f of the kaons; pairs with one: %.5f; mean P of those pairs %.4f\n", sumKaonsHi / sumKaons, sumPairsHi / sumW, sumPHi / std::max(sumPairsHi, 1e-30));
    printf("mean over pairs of sum_k 1100/donors(p_k) for kaons above 0.5: %.5f\n", sumContam / sumW);
}
