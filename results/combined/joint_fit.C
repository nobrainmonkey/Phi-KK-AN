// Run from results/combined/, after the variations of both chains:   root -l -b -q joint_fit.C
//
// COMBINED FIT of dsigma/dpT^2 of the coherent and the incoherent sample. This is the one place
// where the two chains are used together. It gives
//   - the Woods-Saxon radius R and the incoherent slope, with statistical and systematic errors,
//   - the 68% band of the fitted curve and of its coherent and incoherent parts,
//   - the overlap of the two samples (used by <sample>/systematics.C).
//
//     total(t) = A_coh |F_WS(t; R, a)|^2 [1 - c exp(-t / (2 s^2))] + incoherent(t),          t = pT^2
//
// F_WS        form factor of a Woods-Saxon density rho(r) = 1 / (1 + exp((r - R)/a)), F(0) = 1.
//             R (the half-density radius, not an rms radius) is free, a = 0.535 fm is fixed.
// [1 - c exp(-t/(2 s^2))]   the suppression of coherent production at very low pT (the two nuclei are
//             both sources and interfere destructively). c and s are FIXED to the values measured with
//             coherent rho0 in step 12 of the coherent chain (rho_c, rho_s), the same that the MC of
//             the coherent chain is generated with. The 4 coherent bins cannot determine them.
//             Without this factor the form factor alone is too high in the first bin (pT < 30 MeV/c);
//             that fit is printed for comparison.
// incoherent  shape 0 (exponential, nominal):  A_inc exp(-b t)
//             shape 1 (dipole):                A_inc / (1 + t / Q0^2)^4
//
// The data are the NOMINAL cross sections of the two chains (coherent: unfolded, 3 iterations; incoherent:
// bin by bin; whatever cuts.h of each chain sets) with their statistical errors, bins taken as independent. The range between
// them (0.01 < pT^2 < 0.09) has no data: the fit skips that bin, and the curve there is an
// extrapolation of the model. The fit compares the INTEGRAL of the function over each bin with the
// data (option "I"), because the bins are wide.
//
// 1. STATISTICAL BAND of the curve (as in ~/phi-kk-results/combined_t_sys, FitConfidence::choleskyBands,
//    with two changes). The covariance matrix V of the 4 free parameters is factored, V = L L^T. 1000
//    parameter sets p + L z are drawn (z standard normal). The SAME sets are used at every pT^2, so
//    every sampled curve is a curve of the model, and the bands of the total, the coherent and the
//    incoherent part keep all correlations. At each pT^2 the band runs from the 16% to the 84%
//    quantile of the sampled curves, so it can be asymmetric.
//
// 2. c AND s. They are fixed in the fit but have their own uncertainty: sigma_c from the rho fit,
//    sigma_s = 1 MeV/c (how much s moves with the range of the rho fit). The fit is repeated with c
//    and with s shifted by +-1 sigma; this gives how every fitted parameter moves with c and s. In
//    the band every sampled set also gets a random shift of c and s and the matching shift of the
//    parameters. The error on R from c and s is quoted separately.
//
// 3. SYSTEMATIC ERRORS of R and of the incoherent slope: the fit is repeated for every variation of
//    the chains, with that variation's cross sections (a cut that exists in both chains is varied in
//    both). The rules are those of ../SYSTEMATICS.md, and every source is treated as it is for the
//    cross sections (the same decisions, so R and b are consistent with them):
//      Barlow test        Delta = p_var - p_nom, sigma_Delta^2 = |sigma_var^2 - sigma_nom^2|:
//                         ratio <= 1 pass (nothing), > 2 fail (sqrt(Delta^2 - sigma_Delta^2)), between: GREY,
//                         nothing assigned by the macro
//      full difference    same events analysed in another way, and vertex r
//      none               sources for which nothing is assigned to the cross sections by decision
//                         (vertex z, BBC veto, background shape). Their refits are still printed.
//    Several variations of one source: the largest. Sources in quadrature. Uncertainties that only
//    scale a whole sample (eps_BBC, eps_Vz, PID, branching ratio, luminosity, tracking) change the
//    amplitudes and not R or the slope, so they do not enter.
//
// 4. OVERLAP, for each of the two incoherent shapes:
//     in a coherent bin:    fraction = integral of the incoherent part / integral of the total
//     in an incoherent bin: fraction = integral of the coherent part   / integral of the total
//    The larger of the two shapes is used by <sample>/systematics.C, as a one-sided uncertainty.
//
// Reads   ../coherent/output/<variation>/cross_section/cross_section.root, ../incoherent/... : dsigma_dpt2_<method>
//         ../coherent/output/nominal/pt_shape_rho/pt_shape_rho.root : rho_c, rho_c_err, rho_s
// Writes, in output/
//   joint_fit.txt       the fits, the data against the fits, c and s, every variation, the overlap
//   joint_fit.root      TParameter: A_coh_<shape>, R_<shape>, R_<shape>_err, A_inc_<shape>, slope_<shape>, slope_<shape>_err,
//                         chi2_<shape>, suppression_c, suppression_s, R_sys, slope_sys, R_from_cs, slope_from_cs,
//                         overlap_coherent_total, overlap_incoherent_total
//                       TGraphAsymmErrors band_total_<shape>, band_coherent_<shape>, band_incoherent_<shape>
//                         (the 68% bands: statistical, with c and s)  and  band_total_stat_<shape> (statistical only)
//                       TH1D overlap_coherent(_<shape>), overlap_incoherent(_<shape>) against pair pT;
//                       TH1D variation_R, variation_slope (one labelled bin per variation: the fitted value and its error)
//   joint_fit.pdf/.png          the fits with their bands, log scales
//   joint_fit_linear.pdf/.png   the same on linear scales, coherent and incoherent range
#include "TROOT.h"
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphAsymmErrors.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMatrixD.h"
#include "TMatrixDSym.h"
#include "TDecompChol.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TSystem.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

const double hbarc = 0.197327;  // GeV fm
const double skinDepth = 0.535; // fm, fixed
const double tMin = 1e-6;       // lower end of the functions [(GeV/c)^2]

// Woods-Saxon form factor F(q) = Int r rho(r) sin(q r) dr / (q Int r^2 rho(r) dr), q = sqrt(t) / hbar c.
// Simpson rule from 0 to 30 fm.
double woodsSaxonFormFactor(double t, double radius)
{
    if (t < 1e-12) return 1.0;
    double q = std::sqrt(t) / hbarc; // fm^-1
    const int nSteps = 600;          // even
    const double rMax = 30.0;        // fm
    const double step = rMax / nSteps;
    double numerator = 0, normalization = 0;
    for (int i = 0; i <= nSteps; i++)
    {
        double r = i * step;
        double density = 1.0 / (1.0 + std::exp((r - radius) / skinDepth));
        double simpson = (i == 0 || i == nSteps) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        numerator += simpson * r * density * std::sin(q * r);
        normalization += simpson * r * r * density;
    }
    return numerator / (q * normalization);
}
// par: 0 A_coh, 1 R, 2 c, 3 s
double coherentShape(double *x, double *par)
{
    double formFactor = woodsSaxonFormFactor(x[0], par[1]);
    double suppression = 1 - par[2] * std::exp(-x[0] / (2 * par[3] * par[3])); // low pT, see the header
    return par[0] * formFactor * formFactor * suppression;
}
// par: 0 A_inc, 1 b
double incoherentExponential(double *x, double *par) { return par[0] * std::exp(-par[1] * x[0]); }
// par: 0 A_inc, 1 Q0^2
double incoherentDipole(double *x, double *par) { return par[0] / std::pow(1.0 + x[0] / par[1], 4); }
// par: 0 A_coh, 1 R, 2 c, 3 s, 4 A_inc, 5 b or Q0^2
double totalExponential(double *x, double *par) { return coherentShape(x, par) + incoherentExponential(x, par + 4); }
double totalDipole(double *x, double *par) { return coherentShape(x, par) + incoherentDipole(x, par + 4); }

// The method of a name for one sample. A plain name is a variation of that chain: the nominal method of
// its own run (coherent: sideband yield, unfolding; incoherent: sideband yield, bin by bin; read from the
// nominal cross_section.root). A name starting with '@' is another method of the NOMINAL run:
//   "@yield"         the other yield, same correction
//   "@correction"    the other 1-D correction (unfolding <-> bin by bin)
//   "@correction2d"  the 2-D bin by bin
TString methodOf(TString sample, TString variation)
{
    TFile *file = TFile::Open("../" + sample + "/output/nominal/cross_section/cross_section.root");
    int yieldMethod = ((TParameter<int> *)file->Get("yield_method"))->GetVal();
    int correctionMethod = ((TParameter<int> *)file->Get("correction_method"))->GetVal();
    file->Close();
    TString yield = yieldMethod == 0 ? "sideband" : "binfit", otherYield = yieldMethod == 0 ? "binfit" : "sideband";
    TString correction = correctionMethod == 0 ? "binbybin" : "unfolding", otherCorrection = correctionMethod == 0 ? "unfolding" : "binbybin";
    if (variation == "@yield") return otherYield + "_" + correction;
    if (variation == "@correction") return yield + "_" + otherCorrection;
    if (variation == "@correction2d") return "sideband_binbybin2d";
    return yield + "_" + correction;
}

// dsigma/dpT^2 of one chain and one variation
TH1D *crossSectionPt2(TString sample, TString variation)
{
    TString folder = variation.BeginsWith("@") ? TString("nominal") : variation;
    TString method = methodOf(sample, variation);
    TFile *file = TFile::Open("../" + sample + "/output/" + folder + "/cross_section/cross_section.root");
    if (!file || file->IsZombie())
    {
        printf("joint_fit.C: %s variation %s has not been run\n", sample.Data(), folder.Data());
        exit(1);
    }
    TH1D *hist = (TH1D *)file->Get("dsigma_dpt2_" + method);
    if (!hist)
    {
        printf("joint_fit.C: no dsigma_dpt2_%s in %s variation %s\n", method.Data(), sample.Data(), folder.Data());
        exit(1);
    }
    hist->SetDirectory(0);
    file->Close();
    return hist;
}

// One histogram in pT^2 with the coherent bins, an empty gap bin (value 0, error 0: skipped by the fit)
// and the incoherent bins. firstBin, nSampleBins: where the bins of the two samples are (0-based).
TH1D *combinedSpectrum(TString coherentVariation, TString incoherentVariation, TString name, int firstBin[2], int nSampleBins[2])
{
    TH1D *part[2] = {crossSectionPt2("coherent", coherentVariation), crossSectionPt2("incoherent", incoherentVariation)};
    double edges[30], value[30] = {0}, error[30] = {0};
    int nFilled = 0;
    for (int sample = 0; sample < 2; sample++)
    {
        firstBin[sample] = nFilled;
        nSampleBins[sample] = part[sample]->GetNbinsX();
        for (int bin = 1; bin <= part[sample]->GetNbinsX(); bin++)
        {
            edges[nFilled] = part[sample]->GetXaxis()->GetBinLowEdge(bin);
            edges[nFilled + 1] = part[sample]->GetXaxis()->GetBinUpEdge(bin);
            value[nFilled] = part[sample]->GetBinContent(bin);
            error[nFilled] = part[sample]->GetBinError(bin);
            nFilled++;
        }
        if (sample == 0) nFilled++; // the gap bin
    }
    gROOT->cd();
    TH1D *data = new TH1D(name, "", nFilled, edges);
    for (int bin = 1; bin <= nFilled; bin++)
    {
        data->SetBinContent(bin, value[bin - 1]);
        data->SetBinError(bin, error[bin - 1]);
    }
    delete part[0];
    delete part[1];
    return data;
}

// Fit of one spectrum. shape: 0 exponential, 1 dipole. c, s: the fixed suppression. start: start values of
// the 6 parameters. Fills par, err (6 values), chi2, ndf and the covariance of the 4 free parameters
// (order: A_coh, R, A_inc, slope). Returns the fit status.
int fitSpectrum(TH1D *data, int shape, double c, double s, const double *start, double *par, double *err, double &chi2, int &ndf, double covariance[4][4])
{
    double tMax = data->GetXaxis()->GetXmax();
    TF1 total("total_fit", shape == 0 ? totalExponential : totalDipole, tMin, tMax, 6);
    total.SetParameters(start[0], start[1], c, s, start[4], start[5]);
    total.SetParLimits(1, 2, 15);
    total.FixParameter(2, c);
    total.FixParameter(3, s);
    if (shape == 1) total.SetParLimits(5, 0.05, 20);
    // "I": integral of the function in each bin.  "R": function range.  "S": keep the result.  "N": do not store the function.
    TFitResultPtr result = data->Fit(&total, "I R S N Q");
    const int freeIndex[4] = {0, 1, 4, 5};
    for (int i = 0; i < 6; i++)
    {
        par[i] = total.GetParameter(i);
        err[i] = total.GetParError(i);
    }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) covariance[i][j] = result->CovMatrix(freeIndex[i], freeIndex[j]);
    chi2 = total.GetChisquare();
    ndf = total.GetNDF();
    return int(result);
}

void joint_fit()
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetOptFit(0);
    TString outDir = "output/";
    gSystem->mkdir(outDir, true);
    const char *shapeName[2] = {"exponential", "dipole"};
    const char *slopeName[2] = {"b", "Q02"};

    // ---------------------------------------------------------------------------------
    // Nominal data, and the low-pT suppression from coherent rho0 (step 12 of the coherent chain)
    // ---------------------------------------------------------------------------------
    int firstBin[2], nSampleBins[2];
    TH1D *data = combinedSpectrum("nominal", "nominal", "data", firstBin, nSampleBins);
    const int nBins = data->GetNbinsX();
    const double tMax = data->GetXaxis()->GetXmax();
    const double tCoherentMax = data->GetXaxis()->GetBinUpEdge(firstBin[0] + nSampleBins[0]);
    const double tIncoherentMin = data->GetXaxis()->GetBinLowEdge(firstBin[1] + 1);

    TFile *rhoFile = TFile::Open("../coherent/output/nominal/pt_shape_rho/pt_shape_rho.root");
    const double suppressionC = ((TParameter<double> *)rhoFile->Get("rho_c"))->GetVal();
    const double suppressionS = ((TParameter<double> *)rhoFile->Get("rho_s"))->GetVal(); // GeV/c
    const double sigmaC = ((TParameter<double> *)rhoFile->Get("rho_c_err"))->GetVal();    // error of the rho fit
    const double sigmaS = 0.001; // GeV/c: s moves by about 1 MeV/c with the range of the rho fit (its fit error is smaller)
    rhoFile->Close();
    gROOT->cd();

    FILE *out = fopen(outDir + "joint_fit.txt", "w");
    fprintf(out, "# Combined fit of dsigma/dpT^2: A_coh |F_WS(R, a = %.3f fm)|^2 [1 - c exp(-pT^2/(2 s^2))] + incoherent\n", skinDepth);
    fprintf(out, "# R is the Woods-Saxon half-density radius. Low-pT suppression fixed to the coherent rho0 values: c = %.4f +- %.4f, s = %.2f +- %.2f MeV/c\n", suppressionC, sigmaC,
            1000 * suppressionS, 1000 * sigmaS);

    // ---------------------------------------------------------------------------------
    // Nominal fits with the two incoherent shapes
    // ---------------------------------------------------------------------------------
    const double startValues[2][6] = {{250, 6.38, 0, 0, 1.2, 3.4}, {250, 6.38, 0, 0, 1.2, 0.7}};
    double par[2][6], err[2][6], chi2[2], covariance[2][4][4];
    int ndf[2];
    for (int shape = 0; shape < 2; shape++)
    {
        int status = fitSpectrum(data, shape, suppressionC, suppressionS, startValues[shape], par[shape], err[shape], chi2[shape], ndf[shape], covariance[shape]);
        fprintf(out, "\n=== incoherent %s ===\n", shapeName[shape]);
        fprintf(out, "fit status %d, chi2/ndf = %.2f/%d\n", status, chi2[shape], ndf[shape]);
        fprintf(out, "A_coh  = %.4f +- %.4f\nR      = %.4f +- %.4f fm\nA_inc  = %.4f +- %.4f\n%-6s = %.4f +- %.4f\n", par[shape][0], err[shape][0], par[shape][1], err[shape][1],
                par[shape][4], err[shape][4], slopeName[shape], par[shape][5], err[shape][5]);
        fprintf(out, "correlation of (A_coh, R, A_inc, %s):\n", slopeName[shape]);
        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 4; j++) fprintf(out, " %+.3f", covariance[shape][i][j] / std::sqrt(covariance[shape][i][i] * covariance[shape][j][j]));
            fprintf(out, "\n");
        }
        TF1 total("total_print", shape == 0 ? totalExponential : totalDipole, tMin, tMax, 6);
        total.SetParameters(par[shape]);
        fprintf(out, "bin [pT^2]              data                   fit (bin average)    pull\n");
        for (int bin = 1; bin <= nBins; bin++)
        {
            if (data->GetBinError(bin) <= 0) continue;
            double low = std::max(data->GetXaxis()->GetBinLowEdge(bin), tMin), high = data->GetXaxis()->GetBinUpEdge(bin);
            double average = total.Integral(low, high) / (high - low);
            fprintf(out, "%.5f - %.5f    %9.4f +- %8.4f    %9.4f          %+.2f\n", data->GetXaxis()->GetBinLowEdge(bin), high, data->GetBinContent(bin), data->GetBinError(bin), average,
                    (data->GetBinContent(bin) - average) / data->GetBinError(bin));
        }
    }
    // For comparison only: the exponential fit WITHOUT the low-pT suppression (c = 0)
    {
        double parPlain[6], errPlain[6], chi2Plain, covPlain[4][4];
        int ndfPlain;
        fitSpectrum(data, 0, 0, suppressionS, startValues[0], parPlain, errPlain, chi2Plain, ndfPlain, covPlain);
        fprintf(out, "\n=== for comparison: exponential, coherent part WITHOUT the low-pT suppression ===\n");
        fprintf(out, "chi2/ndf = %.2f/%d, A_coh = %.1f +- %.1f, R = %.2f +- %.2f fm\n", chi2Plain, ndfPlain, parPlain[0], errPlain[0], parPlain[1], errPlain[1]);
    }

    // ---------------------------------------------------------------------------------
    // 2. How the fitted parameters move with c and with s: refits at +-1 sigma
    //    dParDc[shape][i], dParDs[shape][i]: shift of parameter i for +1 sigma of c, of s (i: 0 A_coh, 1 R, 4 A_inc, 5 slope)
    // ---------------------------------------------------------------------------------
    double dParDc[2][6], dParDs[2][6];
    fprintf(out, "\n=== sensitivity to c and s (refits at +-1 sigma: c +- %.4f, s +- %.1f MeV/c) ===\n", sigmaC, 1000 * sigmaS);
    for (int shape = 0; shape < 2; shape++)
    {
        double up[6], down[6], e[6], x2, cov[4][4];
        int n;
        fitSpectrum(data, shape, suppressionC + sigmaC, suppressionS, par[shape], up, e, x2, n, cov);
        fitSpectrum(data, shape, suppressionC - sigmaC, suppressionS, par[shape], down, e, x2, n, cov);
        for (int i = 0; i < 6; i++) dParDc[shape][i] = 0.5 * (up[i] - down[i]);
        fitSpectrum(data, shape, suppressionC, suppressionS + sigmaS, par[shape], up, e, x2, n, cov);
        fitSpectrum(data, shape, suppressionC, suppressionS - sigmaS, par[shape], down, e, x2, n, cov);
        for (int i = 0; i < 6; i++) dParDs[shape][i] = 0.5 * (up[i] - down[i]);
        fprintf(out, "%-11s  R: %+.3f fm from c, %+.3f fm from s, together %.3f fm;   %s: %+.4f from c, %+.4f from s, together %.4f\n", shapeName[shape], dParDc[shape][1], dParDs[shape][1],
                std::hypot(dParDc[shape][1], dParDs[shape][1]), slopeName[shape], dParDc[shape][5], dParDs[shape][5], std::hypot(dParDc[shape][5], dParDs[shape][5]));
    }
    double rFromCs = std::hypot(dParDc[0][1], dParDs[0][1]);
    double slopeFromCs = std::hypot(dParDc[0][5], dParDs[0][5]);

    // ---------------------------------------------------------------------------------
    // 1. Bands. Grid in pT^2 (log spaced), the same sampled parameter sets at every point.
    // ---------------------------------------------------------------------------------
    const int nGrid = 320;
    const int nSamples = 1000;
    double grid[nGrid];
    for (int g = 0; g < nGrid; g++) grid[g] = std::exp(std::log(1e-5) + (std::log(tMax) - std::log(1e-5)) * g / (nGrid - 1));
    // band[shape][0 total, 1 coherent, 2 incoherent, 3 total with the statistical part only]
    TGraphAsymmErrors *band[2][4];
    const char *bandName[4] = {"band_total", "band_coherent", "band_incoherent", "band_total_stat"};
    TRandom3 random(20261202); // fixed seed: the same bands in every run
    for (int shape = 0; shape < 2; shape++)
    {
        // V = L L^T for the 4 free parameters
        TMatrixDSym v(4);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) v(i, j) = covariance[shape][i][j];
        TDecompChol cholesky(v);
        if (!cholesky.Decompose())
        {
            printf("joint_fit.C: the covariance matrix of the %s fit is not positive definite, no band\n", shapeName[shape]);
            exit(1);
        }
        TMatrixD upper = cholesky.GetU(); // V = U^T U, so L = U^T
        const int freeIndex[4] = {0, 1, 4, 5};

        // sampled curves: [kind][grid point][sample]
        static std::vector<double> curve[4][nGrid];
        for (int k = 0; k < 4; k++)
            for (int g = 0; g < nGrid; g++) curve[k][g].clear();
        for (int n = 0; n < nSamples; n++)
        {
            // statistical shift of the 4 free parameters
            double z[4], shift[4];
            for (int i = 0; i < 4; i++) z[i] = random.Gaus(0, 1);
            for (int i = 0; i < 4; i++)
            {
                shift[i] = 0;
                for (int j = 0; j < 4; j++) shift[i] += upper(j, i) * z[j]; // L z
            }
            double sampled[6], sampledStat[6];
            for (int i = 0; i < 6; i++) sampledStat[i] = par[shape][i];
            for (int i = 0; i < 4; i++) sampledStat[freeIndex[i]] += shift[i];
            // on top: a random shift of c and s, with the matching move of the fitted parameters
            double zc = random.Gaus(0, 1), zs = random.Gaus(0, 1);
            for (int i = 0; i < 6; i++) sampled[i] = sampledStat[i] + zc * dParDc[shape][i] + zs * dParDs[shape][i];
            sampled[2] = suppressionC + zc * sigmaC;
            sampled[3] = suppressionS + zs * sigmaS;
            if (sampled[1] <= 0 || sampledStat[1] <= 0) continue; // a radius must be positive

            for (int g = 0; g < nGrid; g++)
            {
                double x[1] = {grid[g]};
                double coherentValue = coherentShape(x, sampled);
                double incoherentValue = shape == 0 ? incoherentExponential(x, sampled + 4) : incoherentDipole(x, sampled + 4);
                curve[0][g].push_back(coherentValue + incoherentValue);
                curve[1][g].push_back(coherentValue);
                curve[2][g].push_back(incoherentValue);
                curve[3][g].push_back(shape == 0 ? totalExponential(x, sampledStat) : totalDipole(x, sampledStat));
            }
        }
        for (int k = 0; k < 4; k++)
        {
            band[shape][k] = new TGraphAsymmErrors();
            band[shape][k]->SetName(Form("%s_%s", bandName[k], shapeName[shape]));
            for (int g = 0; g < nGrid; g++)
            {
                double x[1] = {grid[g]};
                double centre;
                if (k == 1) centre = coherentShape(x, par[shape]);
                else if (k == 2) centre = shape == 0 ? incoherentExponential(x, par[shape] + 4) : incoherentDipole(x, par[shape] + 4);
                else centre = shape == 0 ? totalExponential(x, par[shape]) : totalDipole(x, par[shape]);
                std::sort(curve[k][g].begin(), curve[k][g].end());
                int size = curve[k][g].size();
                double low = curve[k][g][int(0.1587 * size)], high = curve[k][g][int(0.8413 * size)];
                band[shape][k]->SetPoint(g, grid[g], centre);
                band[shape][k]->SetPointError(g, 0, 0, std::max(0.0, centre - low), std::max(0.0, high - centre));
            }
        }
    }
    // the band at the centre of every data bin, exponential shape: statistical only against with c and s
    fprintf(out, "\n=== 68%% band of the total curve, exponential shape: -low +high, relative to the curve ===\n");
    fprintf(out, "pT^2          curve      statistical only        with c and s\n");
    for (int bin = 1; bin <= nBins; bin++)
    {
        if (data->GetBinError(bin) <= 0) continue;
        double t = data->GetBinCenter(bin);
        int g = 0;
        for (int k = 0; k < nGrid; k++)
            if (std::abs(std::log(grid[k] / t)) < std::abs(std::log(grid[g] / t))) g = k;
        double centre = band[0][0]->GetY()[g];
        fprintf(out, "%.5f   %9.4f     -%4.1f%% +%4.1f%%          -%4.1f%% +%4.1f%%\n", grid[g], centre, 100 * band[0][3]->GetErrorYlow(g) / centre, 100 * band[0][3]->GetErrorYhigh(g) / centre,
                100 * band[0][0]->GetErrorYlow(g) / centre, 100 * band[0][0]->GetErrorYhigh(g) / centre);
    }

    // ---------------------------------------------------------------------------------
    // 3. Systematic errors of R and of the slope: the exponential fit for every variation
    // ---------------------------------------------------------------------------------
    // source, treatment (0 Barlow, 1 full difference, 2 none: the decision made for the cross sections), and up to three
    // variations as "coherent variation / incoherent variation"
    const int nSources = 16;
    const char *sourceName[nSources] = {"N_prim cut", "vertex r", "vertex z", "nhits", "chi2_KK", "chi2_pipi", "BBC veto", "mass window", "signal shape", "fit range",
                                        "yield method", "correction method", "background shape", "pileup window", "generated pT shape", "generated y shape"};
    const int treatment[nSources] = {0, 1, 2, 0, 0, 0, 2, 1, 1, 1, 1, 1, 2, 1, 1, 2};
    const char *decision[nSources] = {
        "Barlow test. For the cross sections this source is a 4.1% scale of both samples, which does not move R or b.",
        "Full difference of vr3, as for the coherent cross section. The shift comes mostly from the refitted sideband ratio and pileup map, not from the vertex resolution.",
        "Nothing assigned, as for the cross sections.",
        "Barlow test, as for the cross sections.",
        "Barlow test, as for the cross sections.",
        "Barlow test (no pair is affected).",
        "Nothing assigned, as for the cross sections: the BBC treatments agree, what is left is in the error of eps_BBC (a scale).",
        "Full difference, the larger of mass_narrow and mass_wide.",
        "Full difference of signal_template.",
        "Full difference, the larger of fitmax115 and fitmax110.",
        "Full difference: 1-D bin fits against the sideband yield.",
        "Full difference, the larger of the two alternatives to the nominal correction of each sample (coherent: 1-D and 2-D bin by bin; incoherent: unfolding and 2-D bin by bin).",
        "Nothing assigned, as for the cross sections: the shape only enters through the sideband ratio, whose bootstrap uncertainty is in the statistical errors the fit uses.",
        "Full difference, the larger of the 1.5 and 2.5 sigma windows of the pileup weight.",
        "Full difference, the largest of ptshape_phi (coherent) and ptshape_low, ptshape_high (incoherent).",
        "Dropped, as for the cross sections (decision of 2026-12-03); the refit with the incoherent variation is still printed."};
    const char *variationCoherent[nSources][3] = {{"no_nprim2", "", ""}, {"vr3", "", ""}, {"vz35", "vz100", ""}, {"nhits15", "nhits25", ""}, {"chi2kk10", "chi2kk20", ""},
                                                  {"nominal", "nominal", ""}, {"no_bbc_veto", "bbc_both_sides", "nominal"}, {"mass_narrow", "mass_wide", ""}, {"signal_template", "", ""},
                                                  {"fitmax115", "fitmax110", ""}, {"@yield", "", ""}, {"@correction", "@correction2d", ""}, {"bkg_power", "bkg_linear", "nominal"},
                                                  {"pileup_window15", "pileup_window25", ""}, {"ptshape_phi", "nominal", "nominal"}, {"nominal", "", ""}};
    const char *variationIncoherent[nSources][3] = {{"no_nprim2", "", ""}, {"vr3", "", ""}, {"vz35", "vz100", ""}, {"nhits15", "nhits25", ""}, {"chi2kk8", "chi2kk15", ""},
                                                    {"chi2pipi10", "chi2pipi20", ""}, {"no_bbc_veto", "nominal", "bbc_either_side"}, {"mass_narrow", "mass_wide", ""},
                                                    {"signal_template", "", ""}, {"fitmax115", "fitmax110", ""}, {"@yield", "", ""}, {"@correction", "@correction2d", ""},
                                                    {"bkg_power", "bkg_linear", "bkg_sqrtlinear"}, {"pileup_window15", "pileup_window25", ""}, {"nominal", "ptshape_low", "ptshape_high"},
                                                    {"yshape_data", "", ""}};
    fprintf(out, "\n=== systematic errors of R and b: the exponential fit for every variation ===\n");
    fprintf(out, "nominal: R = %.3f +- %.3f fm, b = %.3f +- %.3f (GeV/c)^-2\n", par[0][1], err[0][1], par[0][5], err[0][5]);
    fprintf(out, "%-19s %-42s | %-13s %7s %7s %-5s | %-13s %7s %7s %-5s\n", "source", "variation (coherent / incoherent)", "R [fm]", "Delta", "ratio", "test", "b", "Delta", "ratio", "test");
    int nVariationsTotal = 0;
    for (int k = 0; k < nSources; k++)
        for (int v = 0; v < 3; v++)
            if (TString(variationCoherent[k][v]) != "") nVariationsTotal++;
    TH1D *variationR = new TH1D("variation_R", ";;R [fm]", nVariationsTotal + 1, 0, nVariationsTotal + 1);
    TH1D *variationSlope = new TH1D("variation_slope", ";;b [(GeV/c)^{-2}]", nVariationsTotal + 1, 0, nVariationsTotal + 1);
    variationR->SetBinContent(1, par[0][1]);
    variationR->SetBinError(1, err[0][1]);
    variationR->GetXaxis()->SetBinLabel(1, "nominal");
    variationSlope->SetBinContent(1, par[0][5]);
    variationSlope->SetBinError(1, err[0][5]);
    variationSlope->GetXaxis()->SetBinLabel(1, "nominal");
    double sysR2 = 0, sysSlope2 = 0, assignedR[nSources], assignedSlope[nSources];
    int iVariation = 1;
    for (int k = 0; k < nSources; k++)
    {
        assignedR[k] = 0;
        assignedSlope[k] = 0;
        for (int v = 0; v < 3; v++)
        {
            TString coh = variationCoherent[k][v], inc = variationIncoherent[k][v];
            if (coh == "") continue;
            int fb[2], nb[2];
            TH1D *varied = combinedSpectrum(coh, inc, Form("data_%d_%d", k, v), fb, nb);
            double p[6], e[6], x2, cov[4][4];
            int n;
            int status = fitSpectrum(varied, 0, suppressionC, suppressionS, par[0], p, e, x2, n, cov);
            iVariation++;
            TString label = coh + " / " + inc;
            variationR->SetBinContent(iVariation, p[1]);
            variationR->SetBinError(iVariation, e[1]);
            variationR->GetXaxis()->SetBinLabel(iVariation, label);
            variationSlope->SetBinContent(iVariation, p[5]);
            variationSlope->SetBinError(iVariation, e[5]);
            variationSlope->GetXaxis()->SetBinLabel(iVariation, label);

            // the rule, for R (index 1) and for the slope (index 5)
            double contribution[2] = {0, 0}, ratio[2] = {0, 0}, delta[2] = {0, 0};
            const char *test[2] = {"", ""};
            const int index[2] = {1, 5};
            for (int q = 0; q < 2; q++)
            {
                delta[q] = p[index[q]] - par[0][index[q]];
                double sigmaDelta = std::sqrt(std::abs(e[index[q]] * e[index[q]] - err[0][index[q]] * err[0][index[q]]));
                ratio[q] = sigmaDelta > 0 ? std::abs(delta[q]) / sigmaDelta : 0;
                if (treatment[k] == 1)
                {
                    contribution[q] = std::abs(delta[q]);
                    test[q] = "full";
                }
                else if (treatment[k] == 2) test[q] = "none";
                else if (ratio[q] <= 1) test[q] = "pass";
                else if (ratio[q] > 2)
                {
                    test[q] = "FAIL";
                    contribution[q] = std::sqrt(delta[q] * delta[q] - sigmaDelta * sigmaDelta);
                }
                else test[q] = "GREY";
            }
            if (contribution[0] > assignedR[k]) assignedR[k] = contribution[0];
            if (contribution[1] > assignedSlope[k]) assignedSlope[k] = contribution[1];
            fprintf(out, "%-19s %-42s | %5.2f +- %4.2f %+7.2f %7.2f %-5s | %5.2f +- %4.2f %+7.2f %7.2f %-5s%s\n", sourceName[k], label.Data(), p[1], e[1], delta[0], ratio[0], test[0], p[5], e[5],
                    delta[1], ratio[1], test[1], status != 0 ? "   (fit status not 0)" : "");
            delete varied;
        }
        sysR2 += assignedR[k] * assignedR[k];
        sysSlope2 += assignedSlope[k] * assignedSlope[k];
    }
    // the incoherent shape of the fit itself: dipole against exponential, for R only (the slopes are different quantities)
    double modelR = std::abs(par[1][1] - par[0][1]);
    sysR2 += modelR * modelR;
    fprintf(out, "\n%-19s %10s %10s   %s\n", "source", "R [fm]", "b", "decision");
    for (int k = 0; k < nSources; k++) fprintf(out, "%-19s %10.3f %10.3f   %s\n", sourceName[k], assignedR[k], assignedSlope[k], decision[k]);
    fprintf(out, "%-19s %10.3f %10s   Dipole against exponential incoherent shape in the fit.\n", "incoherent form", modelR, "-");
    double sysR = std::sqrt(sysR2), sysSlope = std::sqrt(sysSlope2);
    fprintf(out, "%-19s %10.3f %10.3f   in quadrature\n", "TOTAL systematic", sysR, sysSlope);
    fprintf(out, "\nresult (exponential incoherent shape):\n");
    fprintf(out, "R = %.2f +- %.2f (stat) +- %.2f (syst) +- %.2f (c, s) fm     Woods-Saxon half-density radius, a = %.3f fm fixed\n", par[0][1], err[0][1], sysR, rFromCs, skinDepth);
    fprintf(out, "b = %.2f +- %.2f (stat) +- %.2f (syst) +- %.2f (c, s) (GeV/c)^-2\n", par[0][5], err[0][5], sysSlope, slopeFromCs);
    printf("R = %.2f +- %.2f (stat) +- %.2f (syst) +- %.2f (c, s) fm;  b = %.2f +- %.2f (stat) +- %.2f (syst) (GeV/c)^-2\n", par[0][1], err[0][1], sysR, rFromCs, par[0][5], err[0][5], sysSlope);

    // ---------------------------------------------------------------------------------
    // 4. Overlap of the two samples, against pair pT
    // ---------------------------------------------------------------------------------
    double ptEdgesCoherent[20], ptEdgesIncoherent[20];
    for (int k = 0; k <= nSampleBins[0]; k++) ptEdgesCoherent[k] = std::sqrt(data->GetXaxis()->GetBinLowEdge(firstBin[0] + k + 1));
    for (int k = 0; k <= nSampleBins[1]; k++) ptEdgesIncoherent[k] = std::sqrt(data->GetXaxis()->GetBinLowEdge(firstBin[1] + k + 1));
    TH1D *overlapCoherent[2], *overlapIncoherent[2];
    double overlapCoherentTotal[2], overlapIncoherentTotal[2];
    TF1 *totalFit[2], *coherentFit[2], *incoherentFit[2];
    fprintf(out, "\n=== overlap of the two samples ===\n");
    for (int shape = 0; shape < 2; shape++)
    {
        totalFit[shape] = new TF1(Form("total_%s", shapeName[shape]), shape == 0 ? totalExponential : totalDipole, tMin, tMax, 6);
        totalFit[shape]->SetParameters(par[shape]);
        coherentFit[shape] = new TF1(Form("coherent_%s", shapeName[shape]), coherentShape, tMin, tMax, 4);
        coherentFit[shape]->SetParameters(par[shape][0], par[shape][1], par[shape][2], par[shape][3]);
        incoherentFit[shape] = new TF1(Form("incoherent_%s", shapeName[shape]), shape == 0 ? incoherentExponential : incoherentDipole, tMin, tMax, 2);
        incoherentFit[shape]->SetParameters(par[shape][4], par[shape][5]);

        overlapCoherent[shape] = new TH1D(Form("overlap_coherent_%s", shapeName[shape]), ";pair p_{T} [GeV/c];incoherent part / total", nSampleBins[0], ptEdgesCoherent);
        overlapIncoherent[shape] = new TH1D(Form("overlap_incoherent_%s", shapeName[shape]), ";pair p_{T} [GeV/c];coherent part / total", nSampleBins[1], ptEdgesIncoherent);
        fprintf(out, "%s: incoherent part inside the coherent bins:", shapeName[shape]);
        for (int k = 0; k < nSampleBins[0]; k++)
        {
            double low = std::max(data->GetXaxis()->GetBinLowEdge(firstBin[0] + k + 1), tMin), high = data->GetXaxis()->GetBinUpEdge(firstBin[0] + k + 1);
            double fraction = incoherentFit[shape]->Integral(low, high) / totalFit[shape]->Integral(low, high);
            overlapCoherent[shape]->SetBinContent(k + 1, fraction);
            fprintf(out, " %.2f%%", 100 * fraction);
        }
        overlapCoherentTotal[shape] = incoherentFit[shape]->Integral(tMin, tCoherentMax) / totalFit[shape]->Integral(tMin, tCoherentMax);
        fprintf(out, "; all coherent bins %.2f%%\n", 100 * overlapCoherentTotal[shape]);
        fprintf(out, "%s: coherent part inside the incoherent bins:", shapeName[shape]);
        for (int k = 0; k < nSampleBins[1]; k++)
        {
            double low = data->GetXaxis()->GetBinLowEdge(firstBin[1] + k + 1), high = data->GetXaxis()->GetBinUpEdge(firstBin[1] + k + 1);
            double fraction = coherentFit[shape]->Integral(low, high) / totalFit[shape]->Integral(low, high);
            overlapIncoherent[shape]->SetBinContent(k + 1, fraction);
            fprintf(out, " %.3f%%", 100 * fraction);
        }
        overlapIncoherentTotal[shape] = coherentFit[shape]->Integral(tIncoherentMin, tMax) / totalFit[shape]->Integral(tIncoherentMin, tMax);
        fprintf(out, "; all incoherent bins %.3f%%\n", 100 * overlapIncoherentTotal[shape]);
    }
    TH1D *overlapCoherentMax = (TH1D *)overlapCoherent[0]->Clone("overlap_coherent");
    TH1D *overlapIncoherentMax = (TH1D *)overlapIncoherent[0]->Clone("overlap_incoherent");
    for (int k = 1; k <= nSampleBins[0]; k++) overlapCoherentMax->SetBinContent(k, std::max(overlapCoherent[0]->GetBinContent(k), overlapCoherent[1]->GetBinContent(k)));
    for (int k = 1; k <= nSampleBins[1]; k++) overlapIncoherentMax->SetBinContent(k, std::max(overlapIncoherent[0]->GetBinContent(k), overlapIncoherent[1]->GetBinContent(k)));
    double coherentTotal = std::max(overlapCoherentTotal[0], overlapCoherentTotal[1]);
    double incoherentTotal = std::max(overlapIncoherentTotal[0], overlapIncoherentTotal[1]);
    fprintf(out, "used as the uncertainty (the larger of the two shapes): incoherent part in the coherent sample %.2f%%, coherent part in the incoherent sample %.3f%%\n", 100 * coherentTotal,
            100 * incoherentTotal);
    fclose(out);
    printf("overlap: incoherent in the coherent sample %.2f%%, coherent in the incoherent sample %.3f%%\n", 100 * coherentTotal, 100 * incoherentTotal);

    // ---------------------------------------------------------------------------------
    // Data points as a graph
    // ---------------------------------------------------------------------------------
    TGraphAsymmErrors *points = new TGraphAsymmErrors();
    for (int bin = 1; bin <= nBins; bin++)
    {
        if (data->GetBinError(bin) <= 0) continue;
        double centre = data->GetBinCenter(bin);
        int point = points->GetN();
        points->SetPoint(point, centre, data->GetBinContent(bin));
        points->SetPointError(point, centre - data->GetXaxis()->GetBinLowEdge(bin), data->GetXaxis()->GetBinUpEdge(bin) - centre, data->GetBinError(bin), data->GetBinError(bin));
    }
    points->SetMarkerStyle(20);
    points->SetMarkerSize(1.1);
    points->SetLineWidth(2);

    int bandColor[3] = {kRed + 1, kBlue + 1, kGreen + 2};
    for (int shape = 0; shape < 2; shape++)
    {
        for (int k = 0; k < 3; k++)
        {
            band[shape][k]->SetFillColorAlpha(bandColor[k], 0.30);
            band[shape][k]->SetLineColor(bandColor[k]);
            band[shape][k]->SetLineWidth(k == 0 ? 3 : 2);
            band[shape][k]->SetLineStyle(k == 0 ? 1 : 2);
        }
    }

    // ---------------------------------------------------------------------------------
    // Plot 1: log scales, both incoherent shapes
    // ---------------------------------------------------------------------------------
    const char *shapeTitle[2] = {"incoherent: A exp(#minus b p_{T}^{2})", "incoherent: A / (1 + p_{T}^{2}/Q_{0}^{2})^{4}"};
    TCanvas *canvas = new TCanvas("canvas", "", 1500, 650);
    canvas->Divide(2, 1);
    for (int shape = 0; shape < 2; shape++)
    {
        canvas->cd(shape + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.05);
        gPad->SetBottomMargin(0.13);
        gPad->SetTicks(1, 1);
        gPad->SetLogx();
        gPad->SetLogy();
        TH1F *frame = gPad->DrawFrame(2e-4, 0.003, 1.0, 1e6, ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]");
        frame->GetYaxis()->SetTitleOffset(1.35);
        for (int k = 2; k >= 0; k--) band[shape][k]->Draw("3 SAME");  // bands
        for (int k = 2; k >= 0; k--) band[shape][k]->Draw("LX SAME"); // central curves
        points->Draw("P SAME");
        TLatex text;
        text.SetNDC();
        text.SetTextFont(42);
        text.SetTextSize(0.032);
        text.DrawLatex(0.42, 0.905, "#phi #rightarrow K^{+}K^{-}, Au+Au 200 GeV, |y| < 0.5");
        text.DrawLatex(0.42, 0.860, "coherent: A |F_{WS}(R)|^{2} #times low-p_{T} suppression");
        text.DrawLatex(0.42, 0.815, shapeTitle[shape]);
        if (shape == 0) text.DrawLatex(0.42, 0.770, Form("R_{WS} = %.2f #pm %.2f (stat) #pm %.2f (syst) fm", par[shape][1], err[shape][1], sysR));
        else text.DrawLatex(0.42, 0.770, Form("R_{WS} = %.2f #pm %.2f (stat) fm", par[shape][1], err[shape][1]));
        if (shape == 0) text.DrawLatex(0.42, 0.725, Form("b = %.2f #pm %.2f #pm %.2f (GeV/c)^{-2}", par[shape][5], err[shape][5], sysSlope));
        if (shape == 1) text.DrawLatex(0.42, 0.725, Form("Q_{0}^{2} = %.2f #pm %.2f (GeV/c)^{2}", par[shape][5], err[shape][5]));
        text.DrawLatex(0.42, 0.680, Form("#chi^{2}/ndf = %.1f / %d, fit to bin integrals", chi2[shape], ndf[shape]));
        TLegend *legend = new TLegend(0.17, 0.15, 0.56, 0.33);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(0.030);
        legend->AddEntry(points, "data, statistical", "pe");
        legend->AddEntry(band[shape][0], "combined fit, 68% band", "lf");
        legend->AddEntry(band[shape][1], "coherent part", "lf");
        legend->AddEntry(band[shape][2], "incoherent part", "lf");
        legend->Draw();
    }
    canvas->Print(outDir + "joint_fit.pdf");
    canvas->Print(outDir + "joint_fit.png");

    // ---------------------------------------------------------------------------------
    // Plot 2: linear scales, the coherent and the incoherent range, exponential shape
    // ---------------------------------------------------------------------------------
    TCanvas *linear = new TCanvas("linear", "", 1500, 650);
    linear->Divide(2, 1);
    double xLow[2] = {0, tIncoherentMin - 0.02}, xHigh[2] = {tCoherentMax * 1.05, tMax + 0.02};
    for (int pad = 0; pad < 2; pad++)
    {
        linear->cd(pad + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.05);
        gPad->SetBottomMargin(0.13);
        gPad->SetTicks(1, 1);
        double top = 0;
        for (int bin = firstBin[pad] + 1; bin <= firstBin[pad] + nSampleBins[pad]; bin++) top = std::max(top, data->GetBinContent(bin) + data->GetBinError(bin));
        TH1F *frame = gPad->DrawFrame(xLow[pad], 0, xHigh[pad], 1.5 * top, ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]");
        frame->GetYaxis()->SetTitleOffset(1.35);
        if (pad == 0) frame->GetXaxis()->SetNdivisions(506);
        int other = pad == 0 ? 2 : 1; // the part of the other sample
        band[0][other]->Draw("3 SAME");
        band[0][0]->Draw("3 SAME");
        band[0][other]->Draw("LX SAME");
        band[0][0]->Draw("LX SAME");
        points->Draw("P SAME");
        TLegend *legend = new TLegend(0.42, 0.72, 0.93, 0.92);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(0.034);
        legend->AddEntry(points, pad == 0 ? "data, coherent bins" : "data, incoherent bins", "pe");
        legend->AddEntry(band[0][0], "combined fit, 68% band", "lf");
        legend->AddEntry(band[0][other], pad == 0 ? "its incoherent part" : "its coherent part", "lf");
        legend->Draw();
    }
    linear->Print(outDir + "joint_fit_linear.pdf");
    linear->Print(outDir + "joint_fit_linear.png");

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "joint_fit.root", "RECREATE");
    data->Write();
    for (int shape = 0; shape < 2; shape++)
    {
        overlapCoherent[shape]->Write();
        overlapIncoherent[shape]->Write();
        for (int k = 0; k < 4; k++) band[shape][k]->Write();
        TParameter<double>(Form("A_coh_%s", shapeName[shape]), par[shape][0]).Write();
        TParameter<double>(Form("A_inc_%s", shapeName[shape]), par[shape][4]).Write();
        TParameter<double>(Form("R_%s", shapeName[shape]), par[shape][1]).Write();
        TParameter<double>(Form("R_%s_err", shapeName[shape]), err[shape][1]).Write();
        TParameter<double>(Form("slope_%s", shapeName[shape]), par[shape][5]).Write();
        TParameter<double>(Form("slope_%s_err", shapeName[shape]), err[shape][5]).Write();
        TParameter<double>(Form("chi2_%s", shapeName[shape]), chi2[shape]).Write();
    }
    overlapCoherentMax->Write();
    overlapIncoherentMax->Write();
    variationR->Write();
    variationSlope->Write();
    TParameter<double>("suppression_c", suppressionC).Write();
    TParameter<double>("suppression_s", suppressionS).Write();
    TParameter<double>("R_sys", sysR).Write();
    TParameter<double>("slope_sys", sysSlope).Write();
    TParameter<double>("R_from_cs", rFromCs).Write();
    TParameter<double>("slope_from_cs", slopeFromCs).Write();
    TParameter<double>("overlap_coherent_total", coherentTotal).Write();
    TParameter<double>("overlap_incoherent_total", incoherentTotal).Write();
    outFile->Close();
}
