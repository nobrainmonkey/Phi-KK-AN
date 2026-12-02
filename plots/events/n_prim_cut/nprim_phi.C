#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include <cmath>
#include <cstdio>

// sel 0: incoherent (0.3<pT<0.9, |y|<0.5); sel 1: coherent (pT<0.1, |y|<0.5)
void count(TTree *t, TString p, TH1D *shift, int sel, long long tab[4][6], long long nvtx[6])
{
    UShort_t bbcE = 0, bbcW = 0, nh1 = 0, nh2 = 0;
    UInt_t nEv = 0;
    Int_t nVtxPrim = 0, nVtx = 0;
    Double_t vx = 0, vy = 0, vz = 0, m = 0, pt = 0, y = 0, pt1 = 0, pt2 = 0, eta1 = 0, eta2 = 0, nsk1 = 0, nsk2 = 0, chiPi = 0;
    t->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcE);
    t->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcW);
    t->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nEv);
    t->SetBranchAddress(p + "_pair_vertex_n_primary_tracks", &nVtxPrim);
    t->SetBranchAddress(p + "_pair_event_nvtx", &nVtx);
    t->SetBranchAddress(p + "_pair_event_vx", &vx);
    t->SetBranchAddress(p + "_pair_event_vy", &vy);
    t->SetBranchAddress(p + "_pair_event_vz", &vz);
    t->SetBranchAddress(p + "_phi_mass", &m);
    t->SetBranchAddress(p + "_phi_pt", &pt);
    t->SetBranchAddress(p + "_phi_rapidity", &y);
    t->SetBranchAddress(p + "_kaon1_pt", &pt1);
    t->SetBranchAddress(p + "_kaon2_pt", &pt2);
    t->SetBranchAddress(p + "_kaon1_eta", &eta1);
    t->SetBranchAddress(p + "_kaon2_eta", &eta2);
    t->SetBranchAddress(p + "_kaon1_nhits", &nh1);
    t->SetBranchAddress(p + "_kaon2_nhits", &nh2);
    t->SetBranchAddress(p + "_kaon1_nsigma_kaon", &nsk1);
    t->SetBranchAddress(p + "_kaon2_nsigma_kaon", &nsk2);
    t->SetBranchAddress(p + "_phi_x2pipi", &chiPi);
    double cMin = shift->GetBinCenter(1), cMax = shift->GetBinCenter(shift->GetNbinsX());
    for (Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if (bbcE != 0 || bbcW != 0) continue;
        if (std::abs(vz + 5) > 45 || std::hypot(vx, vy) > 5) continue;
        if (nh1 < 20 || nh2 < 20) continue;
        if (m <= 1.00 || m >= 1.04) continue;
        if (std::abs(y) >= 0.5) continue;
        if (sel == 0 && !(pt > 0.3 && pt < 0.9)) continue;
        if (sel == 1 && !(pt < 0.1)) continue;
        double p1 = std::min(std::max(pt1 * std::cosh(eta1), cMin), cMax);
        double p2 = std::min(std::max(pt2 * std::cosh(eta2), cMin), cMax);
        double a = nsk1 - shift->Interpolate(p1), b = nsk2 - shift->Interpolate(p2);
        if (a * a + b * b > 10 || chiPi < 15) continue;
        int iv = nVtxPrim <= 2 ? 0 : (nVtxPrim == 3 ? 1 : (nVtxPrim == 4 ? 2 : 3));
        int other = (int)nEv - nVtxPrim;
        int io = other <= 0 ? 0 : (other == 1 ? 1 : (other == 2 ? 2 : (other <= 5 ? 3 : (other <= 10 ? 4 : 5))));
        tab[iv][io]++;
        nvtx[std::min(nVtx, 5)]++;
    }
}

void nprim_phi(TString input_file = "/Users/xihehan/phi-kk-an/data/phi-kk-mudst.root")
{
    TFile *f = TFile::Open(input_file);
    TFile *cal = TFile::Open("/Users/xihehan/phi-kk-an/plots/track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *shift = (TH1D *)cal->Get("hMeanNSigmaKaon");
    const char *selName[2] = {"incoherent 0.3<pT<0.9", "coherent pT<0.1"};
    const char *rowName[4] = {"vtx 2 ", "vtx 3 ", "vtx 4 ", "vtx 5+"};
    for (int sel = 0; sel < 2; sel++)
    {
        long long tab[2][4][6] = {}, nvtx[2][6] = {};
        count((TTree *)f->Get("uls_data"), "uls", shift, sel, tab[0], nvtx[0]);
        count((TTree *)f->Get("ls_data"), "ls", shift, sel, tab[1], nvtx[1]);
        printf("\n=== %s, all phi cuts except N_prim, 1.00<M<1.04 ===\n", selName[sel]);
        printf("rows: primaries at the pair's vertex; cols: primaries at OTHER vertices.  ULS (LS)\n");
        printf("         other=0        1          2        3-5       6-10       >10\n");
        for (int r = 0; r < 4; r++)
        {
            printf("%s", rowName[r]);
            for (int c = 0; c < 6; c++) printf(" %6lld(%3lld)", tab[0][r][c], tab[1][r][c]);
            printf("\n");
        }
        printf("nvtx (ULS): ");
        for (int k = 0; k < 6; k++) printf(" %d:%lld", k, nvtx[0][k]);
        printf("  (5 = 5+)\n");
    }
}
