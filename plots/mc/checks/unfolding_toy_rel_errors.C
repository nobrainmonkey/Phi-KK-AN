// Check (read-only): relative statistical error of every unfolded bin against the number of iterations
// (histograms relErr_<pt|y>_bin<k>_sideband of results/<sample>/output/nominal/unfolding/unfolding.root).
#include "TFile.h"
#include "TH1D.h"
#include <cstdio>

void unfolding_toy_rel_errors() {
  const char *s[2] = {"coherent","incoherent"};
  const char *v[2] = {"pt","y"};
  for (int i=0;i<2;i++) {
    TFile *f = TFile::Open(Form("../../../results/%s/output/nominal/unfolding/unfolding.root", s[i]), "READ");
    for (int j=0;j<2;j++) {
      for (int k=1;k<=7;k++) {
        TH1D *h = (TH1D*)f->Get(Form("relErr_%s_bin%d_sideband", v[j], k));
        if (!h) break;
        printf("%s %s bin%d:", s[i], v[j], k);
        for (int b=1;b<=h->GetNbinsX();b++) printf(" %.2f", h->GetBinContent(b));
        printf("\n");
      }
    }
    f->Close();
  }
}
