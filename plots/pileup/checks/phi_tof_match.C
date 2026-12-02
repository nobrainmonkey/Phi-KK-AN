// Check (read-only): step04 selection (nominal cuts) of the incoherent and the coherent sample on the phi
// data tuple; count the pairs in the mass window with a TOF-matched kaon (tof_time > 0 and tof_pathlength > 0).
// Coherent: without the chi2_KK requirement (the 60 pairs of the text) and with it.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include <cmath>
#include <cstdio>

void phi_tof_match()
{
    const char *base = "../../../results/";
    TH1D *shift[2];
    TFile *wf[2];
    TH1D *wSame[2];
    const char *sample[2] = {"coherent", "incoherent"};
    double shiftMin[2], shiftMax[2];
    for (int s = 0; s < 2; s++)
    {
        TFile *f = TFile::Open(Form("%s%s/output/nominal/nsigma_kaon_shift/nsigma_kaon_shift.root", base, sample[s]));
        shift[s] = (TH1D *)f->Get("hMeanNSigmaKaon");
        shiftMin[s] = shift[s]->GetBinCenter(1);
        shiftMax[s] = shift[s]->GetBinCenter(shift[s]->GetNbinsX());
        wf[s] = TFile::Open(Form("%s%s/output/nominal/pileup_weight/pileup_weight.root", base, sample[s]));
        wSame[s] = (TH1D *)wf[s]->Get("w_same_half");
    }
    TFile *in = TFile::Open("../../../data/phi-kk-mudst.root");
    TTree *tree = (TTree *)in->Get("uls_data");
    Double_t mass, pairPt, pairY, chi2PiPi, vx, vy, vz, pt1, pt2, eta1, eta2, nsk1, nsk2;
    UShort_t nHits1, nHits2, bbcEast, bbcWest, nCrossCm, nWestOnly, nEastOnly;
    UInt_t nPrimary;
    Float_t tt1, tp1, tt2, tp2;
    tree->SetBranchStatus("*", 0);
    const char *br[] = {"uls_phi_mass", "uls_phi_pt", "uls_phi_rapidity", "uls_phi_x2pipi", "uls_pair_event_vx", "uls_pair_event_vy", "uls_pair_event_vz",
                        "uls_kaon1_pt", "uls_kaon2_pt", "uls_kaon1_eta", "uls_kaon2_eta", "uls_kaon1_nsigma_kaon", "uls_kaon2_nsigma_kaon", "uls_kaon1_nhits",
                        "uls_kaon2_nhits", "uls_pair_BBC_Veto_East", "uls_pair_BBC_Veto_West", "uls_pair_event_n_primary_tracks", "uls_pair_vertex_n_cross_cm",
                        "uls_pair_vertex_n_tpc_west_only", "uls_pair_vertex_n_tpc_east_only", "uls_kaon1_tof_time", "uls_kaon1_tof_pathlength",
                        "uls_kaon2_tof_time", "uls_kaon2_tof_pathlength"};
    for (auto b : br) tree->SetBranchStatus(b, 1);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_x2pipi", &chi2PiPi);
    tree->SetBranchAddress("uls_pair_event_vx", &vx);
    tree->SetBranchAddress("uls_pair_event_vy", &vy);
    tree->SetBranchAddress("uls_pair_event_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nsk1);
    tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nsk2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);
    tree->SetBranchAddress("uls_kaon1_tof_time", &tt1);
    tree->SetBranchAddress("uls_kaon1_tof_pathlength", &tp1);
    tree->SetBranchAddress("uls_kaon2_tof_time", &tt2);
    tree->SetBranchAddress("uls_kaon2_tof_pathlength", &tp2);

    // [0] coherent without chi2_KK, [1] coherent with chi2_KK <= 15, [2] incoherent nominal
    long nWin[3] = {}, nWinTof[3] = {}, nWinTof2[3] = {};
    double wWin[3] = {};
    const double fitMassMin = 2 * 0.493677;
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        if (nPrimary != 2) continue;
        if (std::abs(vz + 5) > 45 || std::hypot(vx, vy) > 5) continue;
        if (nHits1 < 20 || nHits2 < 20) continue;
        if (std::abs(pairY) >= 0.5) continue;
        if (mass <= fitMassMin || mass >= 1.2) continue;
        bool inWin = mass > 1.00 && mass < 1.04;
        if (!inWin) continue;
        bool tof1 = tt1 > 0 && tp1 > 0, tof2 = tt2 > 0 && tp2 > 0;
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        for (int s = 0; s < 2; s++)
        {
            bool passVeto = s == 0 ? (bbcEast == 0 && bbcWest == 0) : !(bbcEast != 0 && bbcWest != 0);
            if (!passVeto) continue;
            if (s == 0 && pairPt > 0.1) continue;
            if (s == 1 && (pairPt <= 0.3 || pairPt >= 0.9 || chi2PiPi < 15)) continue;
            double p1 = pt1 * std::cosh(eta1), p2 = pt2 * std::cosh(eta2);
            p1 = std::min(std::max(p1, shiftMin[s]), shiftMax[s]);
            p2 = std::min(std::max(p2, shiftMin[s]), shiftMax[s]);
            double c1 = nsk1 - shift[s]->Interpolate(p1), c2 = nsk2 - shift[s]->Interpolate(p2);
            double chi2KK = c1 * c1 + c2 * c2;
            double w = sameHalf ? wSame[s]->GetBinContent(wSame[s]->FindBin(std::abs(vz + 5))) : 1;
            int idx[2] = {-1, -1};
            if (s == 0) { idx[0] = 0; if (chi2KK <= 15) idx[1] = 1; }
            if (s == 1 && chi2KK <= 10) idx[0] = 2;
            for (int k : idx)
            {
                if (k < 0) continue;
                nWin[k]++;
                wWin[k] += w;
                if (tof1 || tof2) nWinTof[k]++;
                if (tof1 && tof2) nWinTof2[k]++;
            }
        }
    }
    const char *name[3] = {"coherent, no chi2_KK cut", "coherent, chi2_KK <= 15", "incoherent nominal"};
    for (int k = 0; k < 3; k++)
        printf("%-26s window pairs %ld (W_win %.2f), with a TOF-matched kaon %ld, both kaons %ld\n", name[k], nWin[k], wWin[k], nWinTof[k], nWinTof2[k]);
}
