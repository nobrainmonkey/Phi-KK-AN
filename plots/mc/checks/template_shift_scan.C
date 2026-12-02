// Check (read-only): -2 ln L of the template fit against a fixed mass shift (other parameters refitted).
#include "template_peak_error.C"
void template_shift_scan()
{
    const char *sample[2] = {"coherent", "incoherent"};
    for (int s = 0; s < 2; s++)
    {
        TFile *yieldFile = TFile::Open(Form("../../../results/%s/output/nominal/yield_2d/yield_2d.root", sample[s]));
        TH1D *massData = (TH1D *)yieldFile->Get("mass_all");
        massData->SetDirectory(0);
        TFile *effFile = TFile::Open(Form("../../../results/%s/output/nominal/mc_efficiency/mc_efficiency.root", sample[s]));
        TH1D *templ = (TH1D *)effFile->Get("rc_mass");
        templ->SetDirectory(0);
        templ->Scale(1.0 / templ->Integral());
        printf("%s template: %d bins of %.2f MeV\n", sample[s], templ->GetNbinsX(), 1000 * templ->GetBinWidth(1));
        binWidth = massData->GetXaxis()->GetBinWidth(1);
        double fitMassMax = massData->GetXaxis()->GetXmax();
        signalTemplate = templ;
        TF1 *fit = new TF1(Form("scan_%d", s), totalShape, fitMassMin, fitMassMax, 7);
        fit->SetParameters(50, 1.019, 0.001, phiWidth, 50, 1, 5);
        fit->FixParameter(3, phiWidth);
        fit->FixParameter(2, 0.001);
        fit->SetParLimits(1, 1.010, 1.030);
        TFitResultPtr r = massData->Fit(fit, "WLSRQI0");
        double best = r->MinFcnValue(), bestShift = 1000 * (fit->GetParameter(1) - templateMass);
        double p[7];
        fit->GetParameters(p);
        printf("  best shift %+.2f MeV, FCN %.3f\n", bestShift, best);
        double step = s == 0 ? 0.25 : 0.05;
        for (double sh = (s == 0 ? -4 : -0.6); sh <= (s == 0 ? 5.01 : 1.01); sh += step)
        {
            TF1 *g = new TF1(Form("g_%d_%g", s, sh), totalShape, fitMassMin, fitMassMax, 7);
            g->SetParameters(p);
            g->FixParameter(3, phiWidth);
            g->FixParameter(2, 0.001);
            g->FixParameter(1, templateMass + sh / 1000.);
            TFitResultPtr rr = massData->Fit(g, "WLSRQI0");
            printf("  shift %+5.2f  delta(-2lnL) %+.3f\n", sh, 2 * (rr->MinFcnValue() - best));
        }
    }
}
