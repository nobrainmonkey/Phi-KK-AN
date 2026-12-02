// Check (read-only): min and max of the incoherent PID map P(p1, p2) over boxes with both momenta in [0.17, pmax).
#include "TFile.h"
#include "TH2D.h"
#include <cstdio>
void pid_map_range()
{
    TFile *f = TFile::Open("../../../results/incoherent/output/nominal/pid_map/pid_map.root");
    TH2D *m = (TH2D *)f->Get("hTrackDrawP");
    double lims[] = {0.50, 0.60, 0.64, 0.70};
    for (double pmax : lims)
    {
        double lo = 2, hi = -1;
        for (int i = 1; i <= m->GetNbinsX(); i++)
            for (int j = 1; j <= m->GetNbinsY(); j++)
            {
                double x = m->GetXaxis()->GetBinCenter(i), y = m->GetYaxis()->GetBinCenter(j);
                if (x < 0.17 || y < 0.17 || x >= pmax || y >= pmax) continue;
                double v = m->GetBinContent(i, j);
                lo = std::min(lo, v);
                hi = std::max(hi, v);
            }
        printf("both p in [0.17, %.2f): P from %.4f to %.4f\n", pmax, lo, hi);
    }
}
