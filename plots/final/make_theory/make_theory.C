// Makes ../theory.root: every theory curve and every published point of figures 3 and 4.
// Run in this folder:   root -l -b -q make_theory.C
// The fit of figure 3(a) uses our incoherent points, so run it again when the results change (../build.sh does).
//
// In theory.root
//   sartre_smooth_XnXn, sartre_smooth_XnXn_half             Sartre, smooth nucleons: Coulomb XnXn, and with 1/2 (0nXn + Xn0n) added
//   sartre_fluctuating_XnXn, sartre_fluctuating_XnXn_half   the same with fluctuating nucleons            [mb/(GeV/c)^2 against pT^2]
//   E401, ZEUS                                              gamma p -> phi p and gamma p -> phi Y, scaled to our points
//   proton_intact, proton_breakup, proton_breakup_extrapolated, proton_sum    the fitted lines
//   glauber_<phi, jpsi>_<quantum, classical, band>          S_coh against W (GeV), lead
//   S_<alice, star, cms>, S_<...>_syst                      published S_coh against W: points and boxes
//   ratio_<alice, star, cms>, ratio_<...>_syst              S_coh / S_Glauber against x = (M / W)^2
//   jpsi_trend                                              power law through the J/psi points, with 68% band
//   phi_impulse, phi_glauber, phi_..._up, phi_..._down      numbers for our own phi point, used in fig4_suppression.C
#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/Minimizer.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TMatrixD.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>
#include <fstream>

const double massPhi = 1.019461, massJpsi = 3.0969, massProton = 0.938272; // GeV

// ---------------------------------------------------------------------------------
// Published measurements
// ---------------------------------------------------------------------------------
// gamma p -> phi p, W = 8-18 GeV, d sigma / d|t| in ub/GeV^2, bin averages. E401, Phys. Rev. D 40, 1 (1989), HEPData ins285137 table 6
const int nE401 = 7;
const double e401Edge[8] = {0, 0.02, 0.06, 0.14, 0.24, 0.38, 0.62, 1.00};
const double e401Y[7] = {3.07, 2.39, 1.60, 0.88, 0.41, 0.18, 0.03}, e401Error[7] = {0.46, 0.32, 0.23, 0.11, 0.05, 0.02, 0.006};
// gamma p -> phi Y (the proton breaks up), W = 85-105 GeV, the same quantity at |t|. ZEUS, Eur. Phys. J. C 14, 213 (2000), HEPData ins508770 table 6
const int nZeus = 5;
const double zeusT[5] = {0.470, 0.638, 0.901, 1.274, 1.969}, zeusY[5] = {0.870, 0.390, 0.235, 0.124, 0.019};
const double zeusStat[5] = {0.250, 0.090, 0.042, 0.027, 0.005}, zeusSyst[5] = {0.272, 0.147, 0.082, 0.057, 0.015};

// S_coh = sigma(gamma A) / sigma(impulse approximation). Stat: bar in the figure. Syst: box in the figure
// ALICE J/psi, arXiv:2305.19060. They publish sqrt(S), squared here. Bar: uncorrelated errors. Box: correlated errors, migration, flux and impulse approximation
const int nAlice = 9;
const double aliceW[9] = {19.12, 24.55, 31.53, 97.11, 124.69, 160.10, 493.14, 633.21, 813.05};
const double aliceS[9] = {0.8689, 0.9689, 0.9089, 0.4544, 0.4130, 0.3499, 0.2540, 0.2168, 0.2184};
const double aliceStat[9] = {0.0295, 0.0160, 0.0317, 0.1071, 0.0118, 0.1026, 0.0363, 0.0308, 0.0791};
const double aliceSyst[9] = {0.0798, 0.0898, 0.0851, 0.1272, 0.0324, 0.1172, 0.0393, 0.0377, 0.0466};
const double starW[1] = {25.0}, starS[1] = {0.71}, starStat[1] = {0.07}, starSyst[1] = {0.0806}; // STAR J/psi, arXiv:2311.13637
const double cmsW[1] = {73.92}, cmsS[1] = {0.1926}, cmsStat[1] = {0.0021}, cmsSyst[1] = {0.0142}; // CMS phi, arXiv:2504.05193

// Correlation matrix of the ten J/psi points (nine ALICE, one STAR), from the ALICE error table. Edit it by hand if a point changes.
// Common 3.3% (luminosity 2.5, branching ratio 0.5, feed-down 0.6, flux 2), detector 4.5% (|y| < 0.8) or 7.0% (forward), impulse approximation 5%, shared with STAR;
// migration, flux fraction and neutron veto move the two W of one |y| interval in opposite directions
const double jpsiCorrelation[10][10] = {
    {1.00, 0.92, 0.87, 0.13, 0.45, 0.05, 0.39, 0.36, 0.08, 0.19},
    {0.92, 1.00, 0.92, 0.15, 0.47, 0.05, 0.36, 0.28, 0.16, 0.20},
    {0.87, 0.92, 1.00, 0.17, 0.45, 0.01, 0.18, 0.26, 0.12, 0.19},
    {0.13, 0.15, 0.17, 1.00, 0.29, -0.92, -0.22, -0.27, -0.21, 0.05},
    {0.45, 0.47, 0.45, 0.29, 1.00, 0.06, 0.12, 0.09, 0.03, 0.22},
    {0.05, 0.05, 0.01, -0.92, 0.06, 1.00, 0.29, 0.33, 0.24, 0.04},
    {0.39, 0.36, 0.18, -0.22, 0.12, 0.29, 1.00, 0.57, 0.36, 0.09},
    {0.36, 0.28, 0.26, -0.27, 0.09, 0.33, 0.57, 1.00, 0.39, 0.08},
    {0.08, 0.16, 0.12, -0.21, 0.03, 0.24, 0.36, 0.39, 1.00, 0.04},
    {0.19, 0.20, 0.19, 0.05, 0.22, 0.04, 0.09, 0.08, 0.04, 1.00}};

// ---------------------------------------------------------------------------------
// Figure 3(a): one fit to three spectra
//   E401 = p0 exp(-p1 t),   ZEUS = p2 exp(-p3 t),   our incoherent points = p4 exp(-p1 t) + p5 exp(-p3 t)
// ---------------------------------------------------------------------------------
TH1D *ourData = 0;
double binAverage(double slope, double low, double high) { return (exp(-slope * low) - exp(-slope * high)) / (slope * (high - low)); } // of exp(-slope t)
double chi2(const double *p)
{
    double sum = 0;
    for (int i = 0; i < nE401; i++) sum += pow((e401Y[i] - p[0] * binAverage(p[1], e401Edge[i], e401Edge[i + 1])) / e401Error[i], 2);
    for (int i = 0; i < nZeus; i++) sum += pow((zeusY[i] - p[2] * exp(-p[3] * zeusT[i])) / hypot(zeusStat[i], zeusSyst[i]), 2);
    for (int i = 1; i <= ourData->GetNbinsX(); i++)
    {
        double low = ourData->GetBinLowEdge(i), high = ourData->GetBinLowEdge(i + 1);
        sum += pow((ourData->GetBinContent(i) - p[4] * binAverage(p[1], low, high) - p[5] * binAverage(p[3], low, high)) / ourData->GetBinError(i), 2);
    }
    return sum;
}

// ---------------------------------------------------------------------------------
// Figure 4: Glauber calculation as in STARlight (vector dominance, its couplings, cross sections and densities)
// Returns sigma(gamma A) / impulse approximation with multiple scattering of the meson. Quantum: optical limit. Classical: absorption only
// ---------------------------------------------------------------------------------
double glauber(bool jpsi, double W, int A, bool quantum)
{
    double radius = A == 197 ? 6.38 : 6.624, density = A == 197 ? 0.169551 : 0.160696, skin = 0.53; // fm, fm^-3, fm: gold or lead
    double hbarc = 0.19732698;                              // GeV fm
    double coupling = jpsi ? 10.45 : 13.71;                 // f_V^2 / 4 pi
    double slope = jpsi ? 4.0 : 7.0;                        // of d sigma / dt on the proton, GeV^-2
    double sigmaProton = 0.34e-4 * pow(W, 0.22);            // sigma(gamma p -> phi p), fm^2
    if (jpsi) sigmaProton = 0.00406e-4 * pow(W, 0.65) * pow(1 - pow((massJpsi + massProton) / W, 2), 2);
    double sigmaN = sqrt(16 * M_PI * coupling * slope * hbarc * hbarc * 137.036 * sigmaProton); // meson-nucleon cross section, fm^2
    double sigmaA = 0;
    for (double b = 0.025; b < 20; b += 0.05)
    {
        double thickness = 0;
        for (double z = 0.025; z < 20; z += 0.05) thickness += 2 * 0.05 * density / (1 + exp((sqrt(b * b + z * z) - radius) / skin));
        sigmaA += 2 * M_PI * b * 0.05 * (quantum ? 2 * (1 - exp(-sigmaN * thickness / 2)) : 1 - exp(-sigmaN * thickness));
    }
    return pow(sigmaA / (A * sigmaN), 2);
}

// Published points and boxes against W, and divided by the quantum Glauber value against x
void writePoints(const char *name, bool jpsi, int A, int n, const double *W, const double *S, const double *stat, const double *syst)
{
    TGraphErrors points(n), ratio(n);
    TGraphAsymmErrors boxes(n), ratioBoxes(n);
    for (int i = 0; i < n; i++)
    {
        double G = glauber(jpsi, W[i], A, true), x = pow((jpsi ? massJpsi : massPhi) / W[i], 2);
        points.SetPoint(i, W[i], S[i]);
        points.SetPointError(i, 0, stat[i]);
        boxes.SetPoint(i, W[i], S[i]);
        boxes.SetPointError(i, W[i] - W[i] / 1.038, W[i] * 1.038 - W[i], syst[i], syst[i]); // the width of a box has no meaning
        ratio.SetPoint(i, x, S[i] / G);
        ratio.SetPointError(i, 0, stat[i] / G);
        ratioBoxes.SetPoint(i, x, S[i] / G);
        ratioBoxes.SetPointError(i, x - x / 1.09, x * 1.09 - x, syst[i] / G, syst[i] / G);
    }
    points.Write(Form("S_%s", name));
    boxes.Write(Form("S_%s_syst", name));
    ratio.Write(Form("ratio_%s", name));
    ratioBoxes.Write(Form("ratio_%s_syst", name));
}

void make_theory()
{
    TFile *results = TFile::Open("../../../results/combined/output/final_results.root");
    ourData = (TH1D *)results->Get("incoherent/dsigma_dpt2");
    TGraphAsymmErrors *ourSyst = (TGraphAsymmErrors *)results->Get("incoherent/dsigma_dpt2_syst");
    TFile *systematics = TFile::Open("../../../results/incoherent/output/systematics/systematics.root");
    TFile *out = new TFile("../theory.root", "RECREATE");

    // ---- Sartre: sartre.txt is made by sartre/run.sh. Columns: pT^2 low, high, and the four curves
    const char *sartreName[4] = {"sartre_smooth_XnXn", "sartre_smooth_XnXn_half", "sartre_fluctuating_XnXn", "sartre_fluctuating_XnXn_half"};
    TGraph sartre[4];
    double average[4][20] = {}; // of each curve over our bins
    std::ifstream table("sartre.txt");
    std::string comment;
    while (table.peek() == '#') std::getline(table, comment);
    double low, high, y[4];
    while (table >> low >> high >> y[0] >> y[1] >> y[2] >> y[3])
    {
        double t = 0.5 * (low + high);
        int bin = ourData->FindBin(t);
        for (int k = 0; k < 4; k++)
        {
            sartre[k].SetPoint(sartre[k].GetN(), t, y[k]);
            if (bin >= 1 && bin <= ourData->GetNbinsX()) average[k][bin - 1] += y[k] * (high - low) / ourData->GetBinWidth(bin);
        }
    }
    // systematic error that moves all our incoherent points together, relative
    const char *source[6] = {"nprim_cut", "vertex_r", "pileup_weight", "eps_bbc", "branching_ratio", "eps_vz"};
    double common = 0;
    for (int i = 0; i < 6; i++) common = hypot(common, ((TH1D *)systematics->Get(Form("rel_up_%s_pt", source[i])))->GetBinContent(1));
    printf("Sartre for 0.30 < pT < 0.90 GeV/c (measured %.3f mb)\n", ourData->Integral("width"));
    for (int k = 0; k < 4; k++)
    {
        sartre[k].Write(sartreName[k]);
        double sum = 0, rr = 0, rm = 0, mm = 0; // chi2 with the common error treated as correlated
        for (int i = 1; i <= ourData->GetNbinsX(); i++)
        {
            double data = ourData->GetBinContent(i), model = average[k][i - 1], syst = 0.5 * (ourSyst->GetErrorYlow(i - 1) + ourSyst->GetErrorYhigh(i - 1));
            double variance = pow(ourData->GetBinError(i), 2) + syst * syst - pow(common * data, 2);
            sum += model * ourData->GetBinWidth(i);
            rr += (data - model) * (data - model) / variance;
            rm += (data - model) * model / variance;
            mm += model * model / variance;
        }
        printf("   %-29s %.3f mb, chi2 = %.1f for %d points\n", sartreName[k], sum, rr - pow(common * rm, 2) / (1 + common * common * mm), ourData->GetNbinsX());
    }

    // ---- figure 3(a): E401, ZEUS and our points together, without and with breakup of the proton
    ROOT::Math::Functor function(chi2, 6);
    const double start[6] = {3, 5.7, 2, 2.5, 0.9, 0.6};
    double p[6], covariance[6][6];
    for (int breakup = 0; breakup < 2; breakup++)
    {
        ROOT::Math::Minimizer *fit = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
        fit->SetFunction(function);
        fit->SetTolerance(1e-4);
        for (int i = 0; i < 6; i++) fit->SetVariable(i, Form("p%d", i), start[i], 0.05);
        if (!breakup) fit->SetFixedVariable(5, "p5", 0);
        fit->Minimize();
        fit->Hesse();
        for (int i = 0; i < 6; i++)
        {
            p[i] = fit->X()[i];
            for (int j = 0; j < 6; j++) covariance[i][j] = fit->CovMatrix(i, j);
        }
        printf("Free-proton shapes, %s: chi2/ndf = %.1f/%d, slopes %.2f +- %.2f and %.2f +- %.2f, status %d\n", breakup ? "with breakup" : "intact proton only", fit->MinValue(), nE401 + nZeus + ourData->GetNbinsX() - (breakup ? 6 : 5), p[1], fit->Errors()[1], p[3], fit->Errors()[3], fit->Status());
    }
    // share of breakup in our yield, with the error from the covariance matrix
    double share = 0, derivative[6], variance = 0;
    for (int i = -1; i < 6; i++) // i = -1: the value itself
    {
        double value[2];
        for (int side = 0; side < 2; side++)
        {
            double q[6];
            for (int j = 0; j < 6; j++) q[j] = p[j] + (i == j ? (side ? 1e-4 : -1e-4) : 0);
            double intact = q[4] * binAverage(q[1], 0.09, 0.81), broken = q[5] * binAverage(q[3], 0.09, 0.81);
            value[side] = broken / (intact + broken);
        }
        if (i < 0) share = value[0];
        else derivative[i] = (value[1] - value[0]) / 2e-4;
    }
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++) variance += derivative[i] * covariance[i][j] * derivative[j];
    printf("   breakup supplies %.2f +- %.2f of our yield\n", share, sqrt(variance));

    TGraph intact, broken, extrapolated, total;
    for (int i = 0; i <= 200; i++)
    {
        double t = i / 200., a = p[4] * exp(-p[1] * t), b = p[5] * exp(-p[3] * t);
        intact.SetPoint(i, t, a);
        if (t >= zeusT[0]) broken.SetPoint(broken.GetN(), t, b);
        if (t <= zeusT[0]) extrapolated.SetPoint(extrapolated.GetN(), t, b); // ZEUS has no data below |t| = 0.47
        if (t >= 0.05 && t <= 0.85) total.SetPoint(total.GetN(), t, a + b);  // around our points
    }
    intact.Write("proton_intact");
    broken.Write("proton_breakup");
    extrapolated.Write("proton_breakup_extrapolated");
    total.Write("proton_sum");
    TGraphErrors e401(nE401), zeus(nZeus);
    for (int i = 0; i < nE401; i++) e401.SetPoint(i, 0.5 * (e401Edge[i] + e401Edge[i + 1]), e401Y[i] * p[4] / p[0]);
    for (int i = 0; i < nE401; i++) e401.SetPointError(i, 0, e401Error[i] * p[4] / p[0]);
    for (int i = 0; i < nZeus; i++) zeus.SetPoint(i, zeusT[i], zeusY[i] * p[5] / p[2]);
    for (int i = 0; i < nZeus; i++) zeus.SetPointError(i, 0, hypot(zeusStat[i], zeusSyst[i]) * p[5] / p[2]);
    e401.Write("E401");
    zeus.Write("ZEUS");

    // ---- figure 4: Glauber curves for lead, and the published points
    for (int jpsi = 0; jpsi < 2; jpsi++)
    {
        const char *name = jpsi ? "jpsi" : "phi";
        double first = jpsi ? 15 : 10.5, last = jpsi ? 1000 : 88; // GeV
        TGraph quantum, classical;
        TGraphAsymmErrors band; // from the classical to the quantum value
        for (int i = 0; i <= 80; i++)
        {
            double W = first * pow(last / first, i / 80.), up = glauber(jpsi, W, 208, true), down = glauber(jpsi, W, 208, false);
            quantum.SetPoint(i, W, up);
            classical.SetPoint(i, W, down);
            band.SetPoint(i, W, up);
            band.SetPointError(i, 0, 0, up - down, 0);
        }
        quantum.Write(Form("glauber_%s_quantum", name));
        classical.Write(Form("glauber_%s_classical", name));
        band.Write(Form("glauber_%s_band", name));
    }
    writePoints("alice", true, 208, nAlice, aliceW, aliceS, aliceStat, aliceSyst);
    writePoints("star", true, 197, 1, starW, starS, starStat, starSyst);
    writePoints("cms", false, 208, 1, cmsW, cmsS, cmsStat, cmsSyst);

    // ---- figure 4(b): S / S_Glauber = exp(a) (x / 0.001)^b through the ten J/psi points, once with independent and once with correlated errors
    double logX[10], logY[10], jpsiError[10], a[2], b[2], va[2], vb[2], cab[2];
    for (int i = 0; i < 10; i++)
    {
        double W = i < 9 ? aliceW[i] : starW[0], S = i < 9 ? aliceS[i] : starS[0];
        logX[i] = log(pow(massJpsi / W, 2) / 1e-3);
        logY[i] = log(S / glauber(true, W, i < 9 ? 208 : 197, true));
        jpsiError[i] = (i < 9 ? hypot(aliceStat[i], aliceSyst[i]) : hypot(starStat[0], starSyst[0])) / S; // relative
    }
    for (int correlated = 0; correlated < 2; correlated++)
    {
        TMatrixD V(10, 10);
        for (int i = 0; i < 10; i++)
            for (int j = 0; j < 10; j++) V(i, j) = jpsiError[i] * jpsiError[j] * (i == j ? 1 : correlated * jpsiCorrelation[i][j]);
        V.Invert();
        double s = 0, sx = 0, sxx = 0, sy = 0, sxy = 0; // straight line by least squares
        for (int i = 0; i < 10; i++)
            for (int j = 0; j < 10; j++)
            {
                s += V(i, j);
                sx += V(i, j) * logX[i];
                sxx += V(i, j) * logX[i] * logX[j];
                sy += V(i, j) * logY[j];
                sxy += V(i, j) * logX[i] * logY[j];
            }
        double d = s * sxx - sx * sx;
        a[correlated] = (sxx * sy - sx * sxy) / d;
        b[correlated] = (s * sxy - sx * sy) / d;
        va[correlated] = sxx / d;
        vb[correlated] = s / d;
        cab[correlated] = -sx / d;
        printf("J/psi trend, %s errors: %.3f (x / 0.001)^%.3f\n", correlated ? "correlated" : "independent", exp(a[correlated]), b[correlated]);
    }
    TGraphAsymmErrors trend; // line: mean of the two fits. Band: covers both 68% bands
    for (int i = 0; i <= 80; i++)
    {
        double x = 1.1e-5 * pow(3.4e-2 / 1.1e-5, i / 80.), l = log(x / 1e-3), value[2], error[2];
        for (int k = 0; k < 2; k++)
        {
            value[k] = a[k] + b[k] * l;
            error[k] = sqrt(va[k] + 2 * cab[k] * l + vb[k] * l * l);
        }
        double centre = exp(0.5 * (value[0] + value[1]));
        trend.SetPoint(i, x, centre);
        trend.SetPointError(i, 0, 0, centre - exp(std::min(value[0] - error[0], value[1] - error[1])), exp(std::max(value[0] + error[0], value[1] + error[1])) - centre);
    }
    trend.Write("jpsi_trend");

    // ---- numbers for our phi point. S = (sigma_coh - incoherent part in it) / phi_impulse
    // Impulse approximation: STARlight r313 with starlight_impulse.in gives 3.593 mb for all pT, and 0.932 of it is below pT = 0.10 GeV/c
    TParameter<double>("phi_impulse", 3.593 * 0.932).Write();
    TParameter<double>("phi_glauber", glauber(false, sqrt(200 * massPhi), 197, true)).Write();
    // Its relative uncertainty, up and down in S: forward gamma p rate (STARlight 4.27, E401 about 3.6, HERA scaled 4.2 ub/GeV^2), form factor 5%, flux 8%, pT cut 3%.
    // In S / S_Glauber the forward rate enters with the power 0.63, because the Glauber value depends on it as well
    double other = sqrt(0.05 * 0.05 + 0.08 * 0.08 + 0.03 * 0.03);
    TParameter<double>("phi_impulse_up", hypot(0.186, other)).Write();
    TParameter<double>("phi_impulse_down", hypot(0.05, other)).Write();
    TParameter<double>("phi_ratio_up", hypot(0.63 * 0.186, other)).Write();
    TParameter<double>("phi_ratio_down", hypot(0.63 * 0.05, other)).Write();
    out->Close();
}
