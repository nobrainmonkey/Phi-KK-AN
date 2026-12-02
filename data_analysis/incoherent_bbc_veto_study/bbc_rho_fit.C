// Run from data_analysis/incoherent_bbc_veto_study/:   root -l -b -q bbc_rho_fit.C
//
// BBC veto study, part 2: efficiency of the two veto definitions from rho0 -> pi+ pi-, with the
// method of plots/events/BBC_veto.C (the macro behind eps_BBC = 0.826 of the analysis):
// modified Soding fit of the ULS - LS mass spectrum of the pairs passing the veto and of the
// pairs rejected by it, and
//
//     efficiency = Y_pass / (Y_pass + Y_rejected)
//
// with Y = fit yield without the remnant background f_p (nominal), the rho Breit-Wigner yield
// and the plain ULS - LS count as cross-checks. The count in bbc_rho.C still holds the remnant
// background, which is large in the incoherent region and is removed preferentially by the
// veto; the fit takes it out.
//
// Three cases:
//     0  coherent,   veto either side: pT < 0.1, no rapidity cut. This is BBC_veto.C itself,
//        repeated as a check (expected 0.826).
//     1  incoherent, veto either side: 0.3 < pT < 0.9, |y| < 0.5; pass = neither side fired
//     2  incoherent, veto both sides:  0.3 < pT < 0.9, |y| < 0.5; pass = not both sides fired
//
// Input and preselection as in BBC_veto.C: UPCDst rho trees, >= 1 TOF-matched track, pion dE/dx.
// Output: output_rho_fit/bbc_rho_fit.txt and one plot per fit.
#include "../../plots/events/DiPion.h" // MassSpectrum, FitSoding, SodingFull, SodingSignal, SodingRho, kMpi
#include "TFile.h"
#include "TTree.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>

// Error of the integral of a fit component over [low, high], from the fit covariance:
// err^2 = g^T C g, with g_i = d(integral)/d(parameter i) taken numerically (step = 10% of the
// parameter error). TF1::IntegralError does the same but its adaptive integration of the
// gradient fails for the small samples, so it is written out here.
double integralError(TF1 *component, double low, double high, const double *parameters, const TMatrixDSym &covariance)
{
    const int n = 10;
    double gradient[n], shifted[n];
    for (int i = 0; i < n; i++)
    {
        gradient[i] = 0;
        double step = 0.1 * std::sqrt(covariance(i, i));
        if (step <= 0) continue; // parameter without an error (at a limit): no contribution
        for (int j = 0; j < n; j++) shifted[j] = parameters[j];
        shifted[i] = parameters[i] + step;
        component->SetParameters(shifted);
        double up = component->Integral(low, high);
        shifted[i] = parameters[i] - step;
        component->SetParameters(shifted);
        double down = component->Integral(low, high);
        gradient[i] = (up - down) / (2 * step);
    }
    component->SetParameters(parameters);
    double variance = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) variance += gradient[i] * covariance(i, j) * gradient[j];
    return std::sqrt(variance);
}

// Error of the fraction a / (a + b) for two independent yields with errors errA, errB.
double fractionErrorFit(double a, double errA, double b, double errB)
{
    double sum = a + b;
    return std::hypot(b * errA, a * errB) / (sum * sum);
}

void bbc_rho_fit(TString input_file = "../../data/rho_pipi_upcdst.root")
{
    gStyle->SetOptStat(0);
    TString outDir = "output_rho_fit/";
    gSystem->mkdir(outDir, true);

    TFile *file = TFile::Open(input_file, "READ");
    TTree *ulsTree = (TTree *)file->Get("uls_data");
    TTree *lsTree = (TTree *)file->Get("ls_data");

    // ---------------------------------------------------------------------------------
    // Selections ("P" is replaced by uls / ls inside MassSpectrum)
    // ---------------------------------------------------------------------------------
    TString base = "P_pair_n_tof_matched>=1&&abs(P_kaon1_nsigma_pion)<3&&abs(P_kaon2_nsigma_pion)<3";
    TString coherent = "&&P_phi_pt<0.1";
    TString incoherent = "&&P_phi_pt>0.3&&P_phi_pt<0.9&&abs(P_phi_rapidity)<0.5";
    TString neither = "&&P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0";
    TString anySide = "&&(P_pair_BBC_Veto_East!=0||P_pair_BBC_Veto_West!=0)";
    TString bothSides = "&&P_pair_BBC_Veto_East!=0&&P_pair_BBC_Veto_West!=0";
    TString notBoth = "&&!(P_pair_BBC_Veto_East!=0&&P_pair_BBC_Veto_West!=0)";

    const int nCases = 3;
    const char *caseName[nCases] = {"coherent, veto either side (check of BBC_veto.C)", "incoherent, veto either side", "incoherent, veto both sides"};
    const char *caseTag[nCases] = {"coherent_either", "incoherent_either", "incoherent_both"};
    TString passCut[nCases] = {base + coherent + neither, base + incoherent + neither, base + incoherent + notBoth};
    TString rejectedCut[nCases] = {base + coherent + anySide, base + incoherent + anySide, base + incoherent + bothSides};

    const double plotLow = 0.5, fitLow = 0.6, fitHigh = 1.2; // GeV/c^2, as in BBC_veto.C

    FILE *out = fopen(outDir + "bbc_rho_fit.txt", "w");
    fprintf(out, "# BBC veto efficiency from rho0 -> pi pi, Soding fits of the passing and the rejected pairs\n");
    fprintf(out, "# efficiency = Y_pass / (Y_pass + Y_rejected)\n");

    for (int c = 0; c < nCases; c++)
    {
        // [0] passing, [1] rejected
        double yieldTotal[2], yieldTotalErr[2], yieldRho[2], yieldRhoErr[2], count[2], countErr[2], chi2[2];
        int ndf[2];
        for (int s = 0; s < 2; s++)
        {
            TString name = TString(caseTag[c]) + (s == 0 ? "_pass" : "_rejected");
            TH1D *spectrum = MassSpectrum(ulsTree, lsTree, s == 0 ? passCut[c] : rejectedCut[c], name + "_h", plotLow, fitHigh);
            TF1 *fit = new TF1(name + "_fit", SodingFull, fitLow, fitHigh, 10);
            TFitResultPtr result = FitSoding(spectrum, fit);
            TMatrixDSym covariance = result->GetCovarianceMatrix();
            chi2[s] = fit->GetChisquare();
            ndf[s] = fit->GetNDF();

            // yield without the remnant background, over the fit range
            TF1 *signal = new TF1(name + "_signal", SodingSignal, fitLow, fitHigh, 10);
            signal->SetParameters(fit->GetParameters());
            yieldTotal[s] = signal->Integral(fitLow, fitHigh);
            yieldTotalErr[s] = integralError(signal, fitLow, fitHigh, fit->GetParameters(), covariance);
            // rho Breit-Wigner alone, from 2 m_pi to M_rho + 5 Gamma_rho
            TF1 *rho = new TF1(name + "_rho", SodingRho, 2 * kMpi, 2.0, 10);
            rho->SetParameters(fit->GetParameters());
            double rhoHigh = fit->GetParameter(0) + 5 * fit->GetParameter(1);
            yieldRho[s] = rho->Integral(2 * kMpi + 1e-6, rhoHigh);
            yieldRhoErr[s] = integralError(rho, 2 * kMpi + 1e-6, rhoHigh, fit->GetParameters(), covariance);
            // plain ULS - LS count over the fit range (the spectrum is dN/dM, so integrate with the bin width)
            count[s] = spectrum->IntegralAndError(spectrum->FindBin(fitLow + 1e-6), spectrum->FindBin(fitHigh - 1e-6), countErr[s], "width");

            // plot: data, fit, the part without the remnant background, the remnant background
            TCanvas *canvas = new TCanvas(name + "_c", "", 800, 600);
            canvas->SetLeftMargin(0.14);
            canvas->SetBottomMargin(0.12);
            spectrum->SetTitle(";M_{#pi#pi} [GeV/c^{2}];dN/dM_{#pi#pi} [(GeV/c^{2})^{-1}]");
            spectrum->SetMarkerStyle(20);
            spectrum->SetMarkerSize(0.7);
            spectrum->SetLineColor(kBlack);
            spectrum->SetMinimum(0);
            spectrum->SetMaximum(1.5 * spectrum->GetMaximum());
            spectrum->Draw("E1");
            TF1 *remnant = new TF1(name + "_remnant", "[0]+[1]*x", fitLow, fitHigh);
            remnant->SetParameters(fit->GetParameter(8), fit->GetParameter(9));
            fit->SetNpx(1000);
            signal->SetNpx(1000);
            fit->SetLineColor(kRed + 1);
            signal->SetLineColor(kAzure + 2);
            remnant->SetLineColor(kGray + 2);
            remnant->SetLineStyle(2);
            fit->Draw("SAME");
            signal->Draw("SAME");
            remnant->Draw("SAME");
            TLegend *legend = new TLegend(0.52, 0.66, 0.88, 0.86);
            legend->SetBorderSize(0);
            legend->AddEntry(spectrum, "ULS #minus LS", "pe");
            legend->AddEntry(fit, "S#ddot{o}ding fit", "l");
            legend->AddEntry(signal, "without remnant background", "l");
            legend->AddEntry(remnant, "remnant background f_{p}", "l");
            legend->Draw();
            TLatex text;
            text.SetNDC();
            text.SetTextSize(0.035);
            text.DrawLatex(0.14, 0.92, Form("%s: %s", caseName[c], s == 0 ? "passing" : "rejected"));
            text.DrawLatex(0.17, 0.83, Form("#chi^{2}/ndf = %.0f/%d", chi2[s], ndf[s]));
            text.DrawLatex(0.17, 0.78, Form("yield (all #minus f_{p}) = %.0f #pm %.0f", yieldTotal[s], yieldTotalErr[s]));
            canvas->Print(outDir + name + ".png");
            canvas->Print(outDir + name + ".pdf");
        }

        double epsTotal = yieldTotal[0] / (yieldTotal[0] + yieldTotal[1]);
        double epsRho = yieldRho[0] / (yieldRho[0] + yieldRho[1]);
        double epsCount = count[0] / (count[0] + count[1]);
        fprintf(out, "\n%s\n", caseName[c]);
        fprintf(out, "  passing : chi2/ndf %6.1f/%d, yield(all - f_p) %8.0f +- %5.0f, rho BW %8.0f +- %5.0f, count %8.0f +- %4.0f\n", chi2[0], ndf[0], yieldTotal[0], yieldTotalErr[0],
                yieldRho[0], yieldRhoErr[0], count[0], countErr[0]);
        fprintf(out, "  rejected: chi2/ndf %6.1f/%d, yield(all - f_p) %8.0f +- %5.0f, rho BW %8.0f +- %5.0f, count %8.0f +- %4.0f\n", chi2[1], ndf[1], yieldTotal[1], yieldTotalErr[1],
                yieldRho[1], yieldRhoErr[1], count[1], countErr[1]);
        fprintf(out, "  efficiency, yield(all - f_p): %.4f +- %.4f   NOMINAL\n", epsTotal, fractionErrorFit(yieldTotal[0], yieldTotalErr[0], yieldTotal[1], yieldTotalErr[1]));
        fprintf(out, "  efficiency, rho BW          : %.4f +- %.4f\n", epsRho, fractionErrorFit(yieldRho[0], yieldRhoErr[0], yieldRho[1], yieldRhoErr[1]));
        fprintf(out, "  efficiency, ULS - LS count  : %.4f +- %.4f\n", epsCount, fractionErrorFit(count[0], countErr[0], count[1], countErr[1]));
    }
    fclose(out);
    printf("wrote %sbbc_rho_fit.txt and the fit plots\n", outDir.Data());
}
