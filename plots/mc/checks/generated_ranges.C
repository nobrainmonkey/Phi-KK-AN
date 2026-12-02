// Check (read-only): ranges and moments of the generated phi in the embedding minitrees (mass, pT, y,
// vertex per sigma_z sample), and the span of the ZDC coincidence rate of the good-run zdcmb data.
// Reads results/<sample>/output/mc_minitree/minitree.root and results/coherent/output/nominal/data_skim/skim.root.
#include "TFile.h"
#include "TTree.h"
#include "TMath.h"
#include <cstdio>

void generated_ranges() {
  const char *s[2] = {"coherent", "incoherent"};
  for (int i = 0; i < 2; i++) {
    TFile *f = TFile::Open(Form("../../../results/%s/output/mc_minitree/minitree.root", s[i]), "READ");
    TTree *t = (TTree *)f->Get("mc");
    t->SetBranchStatus("*", 0);
    const char *br[7] = {"sigma_vz", "mc_mass", "mc_pt", "mc_y", "mc_vx", "mc_vy", "mc_vz"};
    for (int b = 0; b < 7; b++) t->SetBranchStatus(br[b], 1);
    Float_t sig, m, pt, y, vx, vy, vz;
    t->SetBranchAddress("sigma_vz", &sig);
    t->SetBranchAddress("mc_mass", &m);
    t->SetBranchAddress("mc_pt", &pt);
    t->SetBranchAddress("mc_y", &y);
    t->SetBranchAddress("mc_vx", &vx);
    t->SetBranchAddress("mc_vy", &vy);
    t->SetBranchAddress("mc_vz", &vz);
    double mMin = 1e9, mMax = -1e9, ptMin = 1e9, ptMax = -1e9, yMin = 1e9, yMax = -1e9;
    double n[2] = {0, 0}, sx[2] = {0, 0}, sy[2] = {0, 0}, sz[2] = {0, 0}, sxx[2] = {0, 0}, syy[2] = {0, 0}, szz[2] = {0, 0};
    Long64_t nEntries = t->GetEntries();
    for (Long64_t e = 0; e < nEntries; e++) {
      t->GetEntry(e);
      if (m < mMin) mMin = m;
      if (m > mMax) mMax = m;
      if (pt < ptMin) ptMin = pt;
      if (pt > ptMax) ptMax = pt;
      if (y < yMin) yMin = y;
      if (y > yMax) yMax = y;
      int k = sig < 30 ? 0 : 1;
      n[k]++;
      sx[k] += vx; sy[k] += vy; sz[k] += vz;
      sxx[k] += vx * vx; syy[k] += vy * vy; szz[k] += vz * vz;
    }
    printf("%s: %lld generated phi\n", s[i], nEntries);
    printf("  generated mass %.6f - %.6f GeV/c^2, pT %.4f - %.4f GeV/c, y %.4f - %.4f\n", mMin, mMax, ptMin, ptMax, yMin, yMax);
    for (int k = 0; k < 2; k++) {
      double mx = sx[k] / n[k], my = sy[k] / n[k], mz = sz[k] / n[k];
      printf("  sigma_z sample %s: %.0f events (%.3f); vertex mean (%.3f, %.3f, %.2f) cm, rms (%.3f, %.3f, %.2f) cm\n",
             k == 0 ? "18.6" : "40  ", n[k], n[k] / nEntries, mx, my, mz, TMath::Sqrt(sxx[k] / n[k] - mx * mx),
             TMath::Sqrt(syy[k] / n[k] - my * my), TMath::Sqrt(szz[k] / n[k] - mz * mz));
    }
    f->Close();
  }

  TFile *d = TFile::Open("../../../results/coherent/output/nominal/data_skim/skim.root", "READ");
  TTree *tab = (TTree *)d->Get("zdc_rate_table");
  Double_t rate;
  ULong64_t nev;
  tab->SetBranchAddress("zdc_coincidence_rate", &rate);
  tab->SetBranchAddress("n_events", &nev);
  double rMin = 1e9, rMax = -1e9, nTot = 0, nOut = 0;
  for (Long64_t e = 0; e < tab->GetEntries(); e++) {
    tab->GetEntry(e);
    if (nev == 0) continue;
    nTot += nev;
    if (rate < rMin) rMin = rate;
    if (rate > rMax) rMax = rate;
    if (rate < 1300 || rate >= 6700) nOut += nev;
  }
  printf("data (good-run zdcmb): ZDC coincidence rate %.0f - %.0f Hz; %.0f events, %.2g outside the binning 1300 - 6700 Hz\n",
         rMin, rMax, nTot, nOut);
  d->Close();
}
