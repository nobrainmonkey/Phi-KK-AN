// Check (read-only): step03_pileup_weight.C logic (nominal cuts) for one BBC veto, with the
// in-time fraction of same-half pairs also computed separately for pair pT < 0.1 and 0.3 < pT < 0.9,
// and the valid-ZDC-vertex fraction for TOF-matched and unmatched pairs.
// veto: 1 = either side (coherent chain), 2 = both sides (incoherent chain).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TF1.h"
#include "TRandom3.h"
#include <cmath>
#include <cstdio>
#include <vector>

void rho_intime_by_pt(int veto = 1)
{
    const double massMin = 0.6, massMax = 0.95, pairPtMax = 0.9, nSigmaPionMax = 3, yMax = 1.0, vzMax = 100, vrMax = 5;
    const int nHitsMin = 20;
    const double zdcMax = 1500, centre = -5, windowNSigma = 2;
    const int nDraws = 20, nBins = 9;
    TFile *file = TFile::Open("../../../data/rho_pipi_mudst.root");
    TTree *tree = (TTree *)file->Get("uls_data");
    Double_t pairPt, pairY, mass, vx, vy, vz, ns1, ns2;
    UShort_t bbcEast, bbcWest, nHits1, nHits2, nCrossCm, nWestOnly, nEastOnly;
    Float_t zdcVertex;
    Int_t nTofMatched;
    tree->SetBranchStatus("*", 0);
    const char *br[] = {"uls_phi_pt", "uls_phi_rapidity", "uls_phi_mass", "uls_phi_vx", "uls_phi_vy", "uls_phi_vz", "uls_kaon1_nsigma_pion", "uls_kaon2_nsigma_pion",
                        "uls_kaon1_nhits", "uls_kaon2_nhits", "uls_pair_BBC_Veto_East", "uls_pair_BBC_Veto_West", "uls_pair_event_zdc_vertex_z", "uls_pair_n_tof_matched",
                        "uls_pair_vertex_n_cross_cm", "uls_pair_vertex_n_tpc_west_only", "uls_pair_vertex_n_tpc_east_only"};
    for (auto b : br) tree->SetBranchStatus(b, 1);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_vx", &vx);
    tree->SetBranchAddress("uls_phi_vy", &vy);
    tree->SetBranchAddress("uls_phi_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_nsigma_pion", &ns1);
    tree->SetBranchAddress("uls_kaon2_nsigma_pion", &ns2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_zdc_vertex_z", &zdcVertex);
    tree->SetBranchAddress("uls_pair_n_tof_matched", &nTofMatched);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    std::vector<double> pVz, pZdc, pPt;
    std::vector<int> pTof, pSame;
    long nSel = 0, nSelTof = 0, nValid = 0, nValidTof = 0;
    for (Long64_t e = 0; e < tree->GetEntries(); e++)
    {
        tree->GetEntry(e);
        if (pairPt <= 0 || pairPt >= pairPtMax) continue;
        bool east = bbcEast != 0, west = bbcWest != 0;
        bool pass = veto == 1 ? (!east && !west) : !(east && west);
        if (!pass) continue;
        if (std::abs(ns1) >= nSigmaPionMax || std::abs(ns2) >= nSigmaPionMax) continue;
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
        if (mass <= massMin || mass >= massMax) continue;
        if (std::abs(vz) > vzMax || std::hypot(vx, vy) > vrMax) continue;
        if (std::abs(pairY) >= yMax) continue;
        nSel++;
        if (nTofMatched >= 1) nSelTof++;
        bool valid = std::abs(zdcVertex + 999) > 0.5 && std::abs(zdcVertex) < zdcMax;
        if (!valid) continue;
        nValid++;
        if (nTofMatched >= 1) nValidTof++;
        pVz.push_back(vz);
        pZdc.push_back(zdcVertex);
        pPt.push_back(pairPt);
        pTof.push_back(nTofMatched >= 1);
        pSame.push_back(!(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0)));
    }
    long n = pVz.size();
    printf("veto %d: selected %ld (TOF-matched %ld), valid ZDC %ld (%.4f); valid among TOF-matched %.4f, among unmatched %.4f\n", veto, nSel, nSelTof, nValid,
           nValid / (double)nSel, nValidTof / (double)nSelTof, (nValid - nValidTof) / (double)(nSel - nSelTof));

    TProfile prof("prof", "", 18, -50, 40);
    for (long i = 0; i < n; i++)
        if (pTof[i] && std::abs(pVz[i] - centre) < 45) prof.Fill(pVz[i], pZdc[i]);
    TF1 line("line", "pol1", -50, 40);
    prof.Fit(&line, "Q0R");
    double a = line.GetParameter(0), b = line.GetParameter(1);
    TH1D res("res", "", 200, -200, 200);
    for (long i = 0; i < n; i++)
        if (pTof[i] && std::abs(pVz[i] - centre) < 20) res.Fill((pZdc[i] - a) / b - pVz[i]);
    TF1 core("core", "gaus", -60, 60);
    res.Fit(&core, "Q0R");
    double window = windowNSigma * core.GetParameter(2);
    printf("calibration %.1f + %.3f vz, sigma %.2f, window %.2f\n", a, b, core.GetParameter(2), window);
    std::vector<double> pool;
    for (long i = 0; i < n; i++)
        if (pTof[i]) pool.push_back(pZdc[i]);

    // classes: 0 all pT (chain), 1 pT < 0.1, 2 0.3 < pT < 0.9
    double nTof[3][nBins] = {}, nTofF[3][nBins] = {};
    double nP[3][2][nBins] = {}, nF[3][2][nBins] = {}, nCD[3][2][nBins] = {}, nCF[3][2][nBins] = {}; // [ptclass][0 same, 1 other][bin]
    TRandom3 rin(12345), rout(54321);
    for (long i = 0; i < n; i++)
    {
        double d = std::abs(pVz[i] - centre);
        double cf = 0;
        for (int k = 0; k < nDraws; k++)
        {
            double u = d < 45 ? rin.Rndm() : rout.Rndm();
            double rz = pool[(long)(u * pool.size())];
            if (std::abs((rz - a) / b - pVz[i]) < window) cf++;
        }
        if (std::abs(pVz[i] - (-5)) > 45) continue;
        int bin = -1;
        for (int k = 0; k < nBins; k++)
            if (d >= 5 * k && d < 5 * (k + 1)) bin = k;
        if (bin < 0) continue;
        bool follows = std::abs((pZdc[i] - a) / b - pVz[i]) < window;
        int cls[2] = {0, -1};
        if (pPt[i] < 0.1) cls[1] = 1;
        if (pPt[i] > 0.3 && pPt[i] < 0.9) cls[1] = 2;
        for (int c : cls)
        {
            if (c < 0) continue;
            if (pTof[i]) { nTof[c][bin]++; if (follows) nTofF[c][bin]++; }
            int t = pSame[i] ? 0 : 1;
            nP[c][t][bin]++;
            if (follows) nF[c][t][bin]++;
            nCD[c][t][bin] += nDraws;
            nCF[c][t][bin] += cf;
        }
    }
    const char *cname[3] = {"all pT < 0.9 (chain)", "pT < 0.1", "0.3 < pT < 0.9"};
    for (int c = 0; c < 3; c++)
    {
        printf("\n%s\n bin   same: pairs  f_pairs f_chance f_TOF(class) x(class f_TOF)  x(all-pT f_TOF) | other: x(class f_TOF)\n", cname[c]);
        double sumN = 0, sumNx = 0, sumNxAll = 0, sumOw = 0, sumOwx = 0, sumN2e2 = 0; // error of the mean: bins independent, f_chance error neglected
        for (int k = 0; k < nBins; k++)
        {
            double fP = nF[c][0][k] / nP[c][0][k], fC = nCF[c][0][k] / nCD[c][0][k], fT = nTofF[c][k] / nTof[c][k], fTall = nTofF[0][k] / nTof[0][k];
            double x = (fP - fC) / (fT - fC), xAll = (fP - fC) / (fTall - fC);
            double eP = sqrt(std::max(fP * (1 - fP), 0.25 / nP[c][0][k]) / nP[c][0][k]), eT = sqrt(fT * (1 - fT) / nTof[c][k]);
            double ex = sqrt(pow(eP / (fT - fC), 2) + pow((fP - fC) * eT / pow(fT - fC, 2), 2));
            double fPo = nF[c][1][k] / nP[c][1][k], fCo = nCF[c][1][k] / nCD[c][1][k];
            double xo = (fPo - fCo) / (fT - fCo);
            double ePo = sqrt(std::max(fPo * (1 - fPo), 0.25 / nP[c][1][k]) / nP[c][1][k]);
            double exo = sqrt(pow(ePo / (fT - fCo), 2) + pow((fPo - fCo) * eT / pow(fT - fCo, 2), 2));
            printf(" %2d-%2d  %6.0f  %.3f  %.3f  %.3f   %.3f +- %.3f    %.3f    | %.3f +- %.3f (%4.0f pairs)\n", 5 * k, 5 * k + 5, nP[c][0][k], fP, fC, fT, x, ex, xAll, xo, exo,
                   nP[c][1][k]);
            sumN += nP[c][0][k];
            sumNx += nP[c][0][k] * x;
            sumN2e2 += pow(nP[c][0][k] * ex, 2);
            sumNxAll += nP[c][0][k] * xAll;
            double xoc = std::min(1.0, std::max(0.0, xo));
            sumOw += 1 / (exo * exo);
            sumOwx += xoc / (exo * exo);
        }
        printf(" pair-weighted mean in-time fraction of same-half pairs: %.4f +- %.4f (with class f_TOF), %.4f (with all-pT f_TOF); closure (other, clipped) %.4f +- %.4f\n", sumNx / sumN,
               sqrt(sumN2e2) / sumN, sumNxAll / sumN, sumOwx / sumOw, 1 / sqrt(sumOw));
    }
}
