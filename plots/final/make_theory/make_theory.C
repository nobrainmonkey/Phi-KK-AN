// Makes ../theory.root: every theory curve and every published point of figures 2 to 4.
// Run in this folder:   root -l -b -q make_theory.C
// The fit of figure 3(a) uses our incoherent points, so run it again when the results change (../build.sh does).
//
// In theory.root
//   <sartre,starlight>_pt2_<coherent,incoherent,total>       absolute spectra in Fig. 2, mb/(GeV/c)^2
//   guzey_pt2_coherent_<1,2>, guzey_pt2_incoherent          XnXn estimates from the supplied y=0 spectra
//   sartre_smooth_XnXn, sartre_smooth_XnXn_half             Sartre, smooth nucleons: Coulomb XnXn, and with 1/2 (0nXn + Xn0n) added
//   sartre_fluctuating_XnXn, sartre_fluctuating_XnXn_half   the same with fluctuating nucleons            [mb/(GeV/c)^2 against pT^2]
//   E401, ZEUS                                              gamma p -> phi p and gamma p -> phi Y, scaled to our points
//   proton_intact, proton_breakup, proton_breakup_extrapolated, proton_sum    the fitted lines
//   glauber_<phi, jpsi>_<quantum, classical, band>          S_coh against W (GeV), lead
//   S_<alice, star, cms>, S_<...>_syst                      published S_coh against W: points and boxes
//   ratio_<alice, star, cms>, ratio_<...>_syst              S_coh / S_Glauber against x = (M / W)^2
//   jpsi_trend                                              power law through the J/psi points, with 68% band
//   phi_impulse, phi_glauber, phi_..._up, phi_..._down      numbers for our own phi point, used in fig4_suppression.C
#include "Math/Functor.h"
#include "Minuit2/Minuit2Minimizer.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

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

// ---------------------------------------------------------------------------------
// Figure 3(a). Fit E401, ZEUS and STAR together. Only the two slopes are shared.
// ---------------------------------------------------------------------------------
double exponentialIntegral(double slope, double low, double high)
{
    if (slope == 0) return high - low;
    return (exp(-slope * low) - exp(-slope * high)) / slope;
}

double binAverage(double slope, double low, double high)
{
    return exponentialIntegral(slope, low, high) / (high - low);
}

// Coefficients of the exponentials used in both the fit and the plot.
struct ProtonSpectra
{
    double e401Norm, intactSlope;
    double zeusNorm, breakupSlope;
    double starIntactNorm, starBreakupNorm;
};

ProtonSpectra protonSpectra(const double *p, const TH1D &star)
{
    ProtonSpectra model;
    model.e401Norm = p[0];
    model.intactSlope = p[1];
    model.zeusNorm = p[2];
    model.breakupSlope = p[3];
    const double totalMb = p[4];
    const double breakupFraction = p[5];

    // The two areas in the measured pT^2 range (0.09 to 0.81) sum to totalMb.
    const double low = star.GetXaxis()->GetXmin();
    const double high = star.GetXaxis()->GetXmax();
    const double intactMb = totalMb * (1.0 - breakupFraction);
    const double breakupMb = totalMb * breakupFraction;

    model.starIntactNorm = intactMb / exponentialIntegral(model.intactSlope, low, high);
    model.starBreakupNorm = breakupMb / exponentialIntegral(model.breakupSlope, low, high);
    return model;
}

double protonChi2(const ProtonSpectra &model, const TH1D &star)
{
    // E401 reports bin averages for an intact proton.
    double chi2E401 = 0;
    for (int i = 0; i < nE401; i++)
    {
        double shape = binAverage(model.intactSlope, e401Edge[i], e401Edge[i + 1]);
        double prediction = model.e401Norm * shape;
        chi2E401 += pow((e401Y[i] - prediction) / e401Error[i], 2);
    }

    // ZEUS reports proton breakup at specific values of |t|.
    double chi2Zeus = 0;
    for (int i = 0; i < nZeus; i++)
    {
        double prediction = model.zeusNorm * exp(-model.breakupSlope * zeusT[i]);
        double error = hypot(zeusStat[i], zeusSyst[i]);
        chi2Zeus += pow((zeusY[i] - prediction) / error, 2);
    }

    // STAR uses the sum of the two bin averages and the statistical error.
    double chi2Star = 0;
    for (int bin = 1; bin <= star.GetNbinsX(); bin++)
    {
        double low = star.GetXaxis()->GetBinLowEdge(bin);
        double high = star.GetXaxis()->GetBinUpEdge(bin);
        double intact = model.starIntactNorm * binAverage(model.intactSlope, low, high);
        double breakup = model.starBreakupNorm * binAverage(model.breakupSlope, low, high);
        double residual = star.GetBinContent(bin) - (intact + breakup);
        chi2Star += pow(residual / star.GetBinError(bin), 2);
    }
    return chi2E401 + chi2Zeus + chi2Star;
}

ProtonSpectra fitProtonSpectra(const TH1D &star, bool allowBreakup)
{
    auto chi2 = [&](const double *p)
    {
        const ProtonSpectra model = protonSpectra(p, star);
        return protonChi2(model, star);
    };
    ROOT::Math::Functor objective(chi2, 6);
    ROOT::Minuit2::Minuit2Minimizer fit("Migrad");
    fit.SetFunction(objective);
    fit.SetTolerance(1e-4);

    fit.SetVariable(0, "E401 normalization", 3.0, 0.05);
    fit.SetVariable(1, "intact slope", 5.7, 0.05);
    fit.SetVariable(2, "ZEUS normalization", 2.0, 0.05);
    fit.SetVariable(3, "breakup slope", 2.5, 0.05);
    fit.SetVariable(4, "STAR cross section (mb)", star.Integral("width"), 0.01);
    if (allowBreakup)
        fit.SetVariable(5, "STAR breakup fraction", 0.65, 0.05);
    else
        fit.SetFixedVariable(5, "STAR breakup fraction", 0.0);

    const char *hypothesis = allowBreakup ? "with breakup" : "intact proton only";
    if (!fit.Minimize() || !fit.Hesse() || fit.CovMatrixStatus() != 3)
        throw std::runtime_error(Form("Invalid proton fit or covariance (%s)", hypothesis));

    const int ndf = nE401 + nZeus + star.GetNbinsX() - fit.NFree();
    const ProtonSpectra model = protonSpectra(fit.X(), star);
    printf("Free-proton shapes, %s: chi2/ndf = %.1f/%d, slopes %.2f +- %.2f and %.2f +- %.2f, status %d\n",
           hypothesis, fit.MinValue(), ndf, model.intactSlope, fit.Errors()[1],
           model.breakupSlope, fit.Errors()[3], fit.Status());

    if (allowBreakup)
    {
        const double fraction = fit.X()[5];
        const double error = fit.Errors()[5];
        printf("   breakup supplies %.2f +- %.2f of our yield\n", fraction, error);
    }
    return model;
}

void writeProtonCurves(const ProtonSpectra &model)
{
    TGraph intact, breakup, extrapolated, total;
    for (int i = 0; i <= 200; i++)
    {
        double t = i / 200.0;
        double intactValue = model.starIntactNorm * exp(-model.intactSlope * t);
        double breakupValue = model.starBreakupNorm * exp(-model.breakupSlope * t);
        intact.SetPoint(i, t, intactValue);

        // Below the first ZEUS point the breakup component is drawn dotted.
        if (t >= zeusT[0]) breakup.SetPoint(breakup.GetN(), t, breakupValue);
        if (t <= zeusT[0]) extrapolated.SetPoint(extrapolated.GetN(), t, breakupValue);
        if (t >= 0.05 && t <= 0.85) total.SetPoint(total.GetN(), t, intactValue + breakupValue);
    }
    intact.Write("proton_intact");
    breakup.Write("proton_breakup");
    extrapolated.Write("proton_breakup_extrapolated");
    total.Write("proton_sum");
}

// Scale the published points and their errors for display only, after fitting.
void writeScaledProtonData(const ProtonSpectra &model)
{
    const double e401Scale = model.starIntactNorm / model.e401Norm;
    TGraphErrors e401(nE401);
    for (int i = 0; i < nE401; i++)
    {
        double center = 0.5 * (e401Edge[i] + e401Edge[i + 1]);
        e401.SetPoint(i, center, e401Y[i] * e401Scale);
        e401.SetPointError(i, 0, e401Error[i] * e401Scale);
    }
    e401.Write("E401");

    const double zeusScale = model.starBreakupNorm / model.zeusNorm;
    TGraphErrors zeus(nZeus);
    for (int i = 0; i < nZeus; i++)
    {
        double error = hypot(zeusStat[i], zeusSyst[i]);
        zeus.SetPoint(i, zeusT[i], zeusY[i] * zeusScale);
        zeus.SetPointError(i, 0, error * zeusScale);
    }
    zeus.Write("ZEUS");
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

// Figure 2 uses the same neutron selection for both generators. The last
// column is already the emitter half of single-sided Coulomb excitation.
void writeSpectrum(const char *model, const char *filename)
{
    std::ifstream input(filename);
    std::string header;
    std::getline(input, header);
    TGraph coherent, incoherent, total;
    double low, high, mutual, emitter, coh, previous = 0;
    while (input >> low >> high >> coh >> mutual >> emitter)
    {
        if (std::abs(low - previous) > 1e-10 || high <= low || coh < 0 || mutual < 0 || emitter < 0)
            throw std::runtime_error(Form("Invalid spectrum in %s", filename));
        const double t = (low + high) / 2;
        const int i = total.GetN();
        coherent.SetPoint(i, t, coh);
        incoherent.SetPoint(i, t, mutual + emitter);
        total.SetPoint(i, t, coh + mutual + emitter);
        previous = high;
    }
    if (!input.eof() || std::abs(previous - .81) > 1e-10)
        throw std::runtime_error(Form("Incomplete spectrum in %s", filename));
    coherent.Write(Form("%s_pt2_coherent", model));
    incoherent.Write(Form("%s_pt2_incoherent", model));
    total.Write(Form("%s_pt2_total", model));
}

// V. Guzey, Au+Au at 200 GeV (14 March 2024), Eqs. (2), (11), (13), (16), (17).
// Hold the photonuclear spectrum at y=0 and replace the untagged two-beam
// flux 2 x 23.9 by the appropriate integral over our unit rapidity interval.
void writeGuzey()
{
    std::ifstream flux("sartre/photon_flux.txt");
    std::string comment;
    while (flux.peek() == '#') std::getline(flux, comment);
    double y, both, single, fluxC = 0, fluxI = 0;
    for (int i = 0; i < 100; ++i)
    {
        if (!(flux >> y >> both >> single)) throw std::runtime_error("Incomplete photon flux");
        fluxC += 2 * both / 100;
        fluxI += 2 * (both + single) / 100;
    }
    const double untagged = 2 * 23.9;
    const double slope = 7., incoherentMb = 1.44 * fluxI / untagged;
    TGraph incoherent;
    for (int i = 0; i <= 900; ++i)
    {
        const double pt2 = std::pow(.001 * i, 2);
        incoherent.SetPoint(i, pt2, incoherentMb * slope * std::exp(-slope * pt2));
    }
    incoherent.Write("guzey_pt2_incoherent");
    printf("Guzey flux factors %.6f (coh), %.6f (incoh). Incoherent, 0.30 < pT < 0.90: %.6f mb\n",
           fluxC / untagged, fluxI / untagged, incoherentMb * (exp(-slope * .09) - exp(-slope * .81)));

    // His Fig. 2. Keep the two visible lobes separate where the PDF clips
    // the minimum. No modification for photon pT or two-source interference.
    std::ifstream input("guzey_coherent.txt");
    while (input.peek() == '#') std::getline(input, comment);
    const double tMin = std::pow(massProton * massPhi * massPhi / (14.3 * 14.3), 2);
    TGraph coherent[2];
    int segment;
    double t, rate;
    while (input >> segment >> t >> rate)
    {
        if (segment < 1 || segment > 2 || t < tMin || rate < 0)
            throw std::runtime_error("Invalid Guzey curve");
        auto &curve = coherent[segment - 1];
        curve.SetPoint(curve.GetN(), t - tMin, rate * fluxC / untagged);
    }
    for (int i = 0; i < 2; ++i)
    {
        if (coherent[i].GetN() < 2) throw std::runtime_error("Missing Guzey coherent input");
        coherent[i].Write(Form("guzey_pt2_coherent_%d", i + 1));
    }
}

void make_theory()
{
    // STARlight production rate before decay, and pair counts from the same run.
    std::ifstream impulse("starlight_impulse.txt");
    std::string header;
    std::getline(impulse, header);
    double totalMb;
    int generated, accepted;
    if (!(impulse >> totalMb >> generated >> accepted) || totalMb <= 0 || accepted <= 0 || accepted > generated)
        throw std::runtime_error("Invalid starlight_impulse.txt. Run ./run_impulse.sh");

    TFile *results = TFile::Open("../../../results/combined/output/final_results.root");
    TH1D *ourData = (TH1D *)results->Get("incoherent/dsigma_dpt2");
    TGraphAsymmErrors *ourSyst = (TGraphAsymmErrors *)results->Get("incoherent/dsigma_dpt2_syst");
    TFile *systematics = TFile::Open("../../../results/incoherent/output/systematics/systematics.root");
    TFile *out = new TFile("../theory.root", "RECREATE");
    writeSpectrum("sartre", "sartre_spectrum.txt");
    writeSpectrum("starlight", "starlight.txt");
    writeGuzey();

    // ---- Sartre: sartre.txt is made by sartre/run.sh. Columns: pT^2 low, high, and the four curves
    const char *sartreName[4] = {"sartre_smooth_XnXn", "sartre_smooth_XnXn_half", "sartre_fluctuating_XnXn", "sartre_fluctuating_XnXn_half"};
    TGraph sartre[4];
    const int nBins = ourData->GetNbinsX();
    std::vector<std::vector<double>> average(4, std::vector<double>(nBins, 0.0));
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
            if (bin >= 1 && bin <= nBins)
                average[k][bin - 1] += y[k] * (high - low) / ourData->GetBinWidth(bin);
        }
    }
    // systematic error that moves all our incoherent points together, relative
    const char *source[6] = {"nprim_cut", "vertex_r", "pileup_weight", "eps_bbc", "branching_ratio", "eps_vz"};
    double common = 0;
    for (int i = 0; i < 6; i++)
    {
        TH1D *relativeError = (TH1D *)systematics->Get(Form("rel_up_%s_pt", source[i]));
        common = hypot(common, relativeError->GetBinContent(1));
    }

    // Remove the shared normalization uncertainty here. It enters the fit once as a penalty.
    std::vector<double> data(nBins), uncorrelatedVariance(nBins);
    for (int i = 0; i < nBins; i++)
    {
        data[i] = ourData->GetBinContent(i + 1);
        double stat = ourData->GetBinError(i + 1);
        double syst = 0.5 * (ourSyst->GetErrorYlow(i) + ourSyst->GetErrorYhigh(i));
        uncorrelatedVariance[i] = stat * stat + syst * syst - pow(common * data[i], 2);
        if (uncorrelatedVariance[i] <= 0)
            throw std::runtime_error(Form("Invalid Sartre comparison variance in bin %d", i + 1));
    }

    printf("Sartre for 0.30 < pT < 0.90 GeV/c (measured %.3f mb)\n", ourData->Integral("width"));
    for (int k = 0; k < 4; k++)
    {
        // Keep the plotted curve and its integral at the original Sartre normalization.
        sartre[k].Write(sartreName[k]);
        const auto &model = average[k];
        double crossSection = 0;
        for (int i = 0; i < nBins; i++)
            crossSection += model[i] * ourData->GetBinWidth(i + 1);

        // For the shape test, remove the normalization penalty. Keep the
        // same point-to-point errors and the original curves in theory.root.
        for (bool shapeOnly : {false, true})
        {
            auto sartreChi2 = [&](const double *p)
            {
                double normalization = p[0];
                double chi2 = 0;
                for (int i = 0; i < nBins; i++)
                {
                    double residual = data[i] - normalization * model[i];
                    chi2 += residual * residual / uncorrelatedVariance[i];
                }
                if (!shapeOnly && common > 0)
                    chi2 += pow((normalization - 1.0) / common, 2);
                return chi2;
            };

            double normalization = 1.0;
            if (shapeOnly || common > 0)
            {
                ROOT::Math::Functor objective(sartreChi2, 1);
                ROOT::Minuit2::Minuit2Minimizer fit("Migrad");
                fit.SetFunction(objective);
                fit.SetVariable(0, "normalization", 1.0, 0.01);
                if (!fit.Minimize())
                    throw std::runtime_error(Form("Normalization fit failed for %s", sartreName[k]));
                normalization = fit.X()[0];
            }
            if (shapeOnly)
                printf("   %-29s shape only: chi2/ndf = %.1f/%d, free normalization = %.5f\n",
                       sartreName[k], sartreChi2(&normalization), nBins - 1, normalization);
            else
                printf("   %-29s %.3f mb, chi2 = %.1f for %d points, fitted normalization = %.5f\n",
                       sartreName[k], crossSection, sartreChi2(&normalization), nBins, normalization);
        }
    }

    // Figure 3(a). Both fits include all three experiments. Plot the two-component fit.
    fitProtonSpectra(*ourData, false);
    const ProtonSpectra withBreakup = fitProtonSpectra(*ourData, true);
    writeProtonCurves(withBreakup);
    writeScaledProtonData(withBreakup);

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

    // ---- figure 4(b): one weighted line in log space, treating the J/psi points as independent
    TGraphErrors logRatio;
    for (int i = 0; i <= nAlice; i++)
    {
        bool alice = i < nAlice;
        double W = alice ? aliceW[i] : starW[0], S = alice ? aliceS[i] : starS[0];
        double error = alice ? hypot(aliceStat[i], aliceSyst[i]) : hypot(starStat[0], starSyst[0]);
        double x = pow(massJpsi / W, 2), ratio = S / glauber(true, W, alice ? 208 : 197, true);
        logRatio.SetPoint(i, log(x / 1e-3), log(ratio));
        logRatio.SetPointError(i, 0, error / S);
    }
    TFitResultPtr fit = logRatio.Fit("pol1", "QSN");
    if (int(fit) != 0 || !fit->IsValid()) throw std::runtime_error("J/psi trend fit failed");
    double a = fit->Parameter(0), b = fit->Parameter(1);
    printf("J/psi trend: %.6f (x / 0.001)^%.6f, chi2/ndf = %.3f/%d\n", exp(a), b, fit->Chi2(), fit->Ndf());

    // Pointwise 68% band from the intercept and slope of the same fit.
    TGraphAsymmErrors trend;
    for (int i = 0; i <= 80; i++)
    {
        double x = 1.1e-5 * pow(3.4e-2 / 1.1e-5, i / 80.), l = log(x / 1e-3);
        double value = a + b * l;
        double error = sqrt(fit->CovMatrix(0, 0) + 2 * l * fit->CovMatrix(0, 1) + l * l * fit->CovMatrix(1, 1));
        trend.SetPoint(i, x, exp(value));
        trend.SetPointError(i, 0, 0, exp(value) - exp(value - error), exp(value + error) - exp(value));
    }
    trend.Write("jpsi_trend");

    // ---- numbers for our phi point. S = (sigma_coh - incoherent part in it) / phi_impulse
    // XnXn, |y| < 0.5, pair pT <= 0.10 GeV/c. See run_impulse.sh.
    double fraction = double(accepted) / generated;
    TParameter<double>("phi_impulse", totalMb * fraction).Write();
    printf("STARlight IA: %.3f mb x %d/%d = %.6f mb\n", totalMb, accepted, generated, totalMb * fraction);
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
