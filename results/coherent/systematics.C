// Run from results/coherent/, after the variations and ../combined/joint_fit.C:   root -l -b -q systematics.C
//
// SYSTEMATIC UNCERTAINTIES of the coherent cross sections. Every source, its value and the decision
// behind it are in the table "sources" below and, in words, in ../SYSTEMATICS.md.
//
// Differential prescription (../PtSystematics.h):
//   * Test nhits and chi2_KK in every pT and y bin. Use the full
//     shifts in each bin for the mass window, signal shape, fit range,
//     yield method, correction method and generated pT spectrum.
//   * Take the largest eligible shift PER SOURCE in each bin. The 2-D
//     correction tests the joint (pT,y) efficiency. It also treats migration
//     differently, so its shift cannot be attributed to rapidity alone.
//   * For overlap use the downward joint-fit contribution per pT bin and
//     the sample-wide downward fraction for y.
//     Apply the sample-level Nprim, vertex, BBC, pileup and branching-ratio
//     terms across the spectrum. The one-sided step 15 PID bound is also
//     common. It is separate from the chi2_KK cut test.
//   * d sigma/dpT^2 takes the same fractions as d sigma/dpT.
// For integrated sigma first sum the signed bin cross sections of a variation.
// Fit parameters use refits of the varied spectra.
//
// Treatment of a source:
//   0  Barlow test of its cut variations. Delta = x_var - x_nom, sigma_Delta^2 = |sigma_var^2 - sigma_nom^2|,
//      ratio = |Delta| / sigma_Delta.
//          ratio <= 1        pass: nothing assigned
//          ratio >  2        fail: sqrt(Delta^2 - sigma_Delta^2)
//          1 < ratio <= 2    grey: nothing assigned here, the line is marked GREY. A grey source is assigned
//                            only if something independent supports it; that is decided by hand and then
//                            written into the table as treatment 1 or 2.
//      Several variations: the largest.
//   1  full difference |x_var - x_nom| (the larger one of its variations): the same events analysed in
//      another way, or a case where the Barlow formula does not apply and the shift is taken as it is.
//   2  a fixed value from the table (or read from a step of the chain), with its reason.
//   3  the pileup weight: map statistics and method closure, from step 19.
//   4  nothing assigned, by decision; the reason is in the table. The variations are still listed.
//   5  overlap with the other sample, from ../combined/joint_fit.C, per pT bin; one-sided (the cross
//      section can only be too high by it). For dsigma/dy the value of the whole sample is used.
//
// Tracking efficiency and luminosity are unassigned and excluded from the band.
//
// Reads   output/<variation>/cross_section/cross_section.root of nominal and of every variation,
//         output/nominal/bbc_efficiency, vz_efficiency, pileup_uncertainty, ../combined/output/joint_fit.root
// Writes, in output/systematics/
//   systematics.txt                 integrated tests, decisions, cross sections and per-bin assignments
//   pt_assignments.txt, y_assignments.txt   signed shifts and binwise tests
//   pt_summary.tsv, y_summary.tsv           cross sections and errors for the note
//   systematics.root                dsigma_dpt, dsigma_dpt2, dsigma_dy (TH1D, statistical errors) and <name>_syst
//                                   (TGraphAsymmErrors, systematic errors); for every source rel_up_<tag>_pt,
//                                   rel_down_<tag>_pt, rel_up_<tag>_y, rel_down_<tag>_y; the totals rel_up_total_*, rel_down_total_*
//   sources/<tag>.root              one file per source: the same four histograms, integrated up/down and treatment,
//                                   decision, pt_rule and y_rule metadata, nominal and varied spectra
//   systematics_bands.pdf/.png      the cross sections with statistical bars and the systematic band;
//                                   dsigma/dpT^2 in linear and in log scale
//   systematics_sources.pdf/.png    every source on its own
#include "TFile.h"
#include "../PtSystematics.h"
#include "TH1D.h"
#include "TGraphAsymmErrors.h"
#include "TParameter.h"
#include "TNamed.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TString.h"
#include <cmath>
#include <vector>
#include <cstdio>

// Placeholders only. Neither enters the systematic total.
const double globalTracking = 0;   // TO BE SET
const double globalLuminosity = 0; // TO BE SET

// The nominal method of this sample, read from the nominal run (cuts.h: yieldMethod, correctionMethod).
// Coherent: sideband yield, unfolding. Incoherent: sideband yield, bin by bin.
TString nominalYield = "sideband", nominalCorrection = "binbybin";
void readNominalMethod()
{
    TFile *file = TFile::Open("output/nominal/cross_section/cross_section.root");
    int yieldMethod = ((TParameter<int> *)file->Get("yield_method"))->GetVal();
    int correctionMethod = ((TParameter<int> *)file->Get("correction_method"))->GetVal();
    nominalYield = yieldMethod == 0 ? "sideband" : "binfit";
    nominalCorrection = correctionMethod == 0 ? "binbybin" : "unfolding";
    file->Close();
}
// Method of a name. A plain name is a variation of the chain: the nominal method of its own run.
// A name starting with '@' is another method of the NOMINAL run:
//   "@yield"         the other yield, same correction
//   "@correction"    the other 1-D correction (unfolding <-> bin by bin), same yield
//   "@correction2d"  the 2-D bin by bin (sideband yield)
TString methodOf(TString variation)
{
    TString otherYield = nominalYield == "sideband" ? "binfit" : "sideband";
    TString otherCorrection = nominalCorrection == "binbybin" ? "unfolding" : "binbybin";
    if (variation == "@yield") return otherYield + "_" + nominalCorrection;
    if (variation == "@correction") return nominalYield + "_" + otherCorrection;
    if (variation == "@correction2d") return "sideband_binbybin2d";
    return nominalYield + "_" + nominalCorrection;
}
// histogram of one variation
TH1D *crossSection(TString variation, TString observable)
{
    TString folder = variation.BeginsWith("@") ? TString("nominal") : variation;
    TString method = methodOf(variation);
    TFile *file = TFile::Open("output/" + folder + "/cross_section/cross_section.root");
    if (!file || file->IsZombie())
    {
        printf("systematics.C: variation %s has not been run\n", folder.Data());
        exit(1);
    }
    TH1D *hist = file->Get<TH1D>("dsigma_" + observable + "_" + method);
    if (!hist) throw std::runtime_error("Missing " + observable + " for " + variation + " (" + method + ")");
    hist->SetDirectory(0);
    file->Close();
    return hist;
}

// sum of the pT bins [mb] and its error (bins in quadrature)
void integrated(const TH1D *hist, double &sum, double &error)
{
    sum = 0;
    double variance = 0;
    for (int b = 1; b <= hist->GetNbinsX(); b++)
    {
        sum += hist->GetBinContent(b) * hist->GetBinWidth(b);
        variance += std::pow(hist->GetBinError(b) * hist->GetBinWidth(b), 2);
    }
    error = std::sqrt(variance);
}

double readParameter(TString fileName, TString name)
{
    TFile *file = TFile::Open(fileName);
    double value = ((TParameter<double> *)file->Get(name))->GetVal();
    file->Close();
    return value;
}

void systematics(TString folder = "systematics")
{
    readNominalMethod();
    gStyle->SetOptStat(0);
    TString outDir = "output/" + folder + "/";
    gSystem->mkdir(outDir + "sources", true);
    const char *sampleTitle = "Coherent";

    // ---------------------------------------------------------------------------------
    // The sources: name, tag (for histogram and file names), treatment (see the header),
    // up to three variations, fixed values and integrated decisions. The pT and y rules
    // are printed in parts 4 and 5 and stored in sources/<tag>.root.
    // ---------------------------------------------------------------------------------
    const int nSources = 20;
    const int kEpsBbc = 16, kEpsVz = 17; // rows whose value is read from the chain
    const char *sourceName[nSources] = {"N_prim cut", "vertex r", "vertex z", "nhits", "chi2_KK", "BBC veto", "mass window", "signal shape", "fit range",
                                        "yield method", "correction method", "background shape", "pileup weight", "generated pT shape", "generated y shape",
                                        "incoherent overlap", "eps_BBC", "eps_Vz", "kaon PID", "branching ratio"};
    const char *sourceTag[nSources] = {"nprim_cut", "vertex_r", "vertex_z", "nhits", "chi2_kk", "bbc_veto", "mass_window", "signal_shape", "fit_range",
                                       "yield_method", "correction_method", "background_shape", "pileup_weight", "generated_pt_shape", "generated_y_shape",
                                       "incoherent_overlap", "eps_bbc", "eps_vz", "kaon_pid", "branching_ratio"};
    const int treatment[nSources] = {2, 1, 4, 0, 0, 4, 1, 1, 1, 1, 1, 4, 3, 1, 4, 5, 2, 2, 2, 2};
    const char *variations[nSources][3] = {{"no_nprim2", "", ""}, {"vr3", "", ""}, {"vz35", "vz100", ""}, {"nhits15", "nhits25", ""}, {"chi2kk10", "chi2kk20", ""},
                                           {"no_bbc_veto", "bbc_both_sides", ""}, {"mass_narrow", "mass_wide", ""}, {"signal_template", "", ""}, {"fitmax115", "fitmax110", ""},
                                           {"@yield", "", ""}, {"@correction", "@correction2d", ""}, {"bkg_power", "bkg_linear", ""}, {"", "", ""},
                                           {"ptshape_phi", "", ""}, {"", "", ""}, {"", "", ""}, {"", "", ""}, {"", "", ""}, {"", "", ""}, {"", "", ""}};
    // N_prim: the value measured with the incoherent sample (results/incoherent/systematics.C, source "N_prim cut").
    // kaon PID: eps_PID = 1.00 - 0.02 (step 15). Branching ratio: PDG 0.491 +- 0.005.
    double fixedUp[nSources] = {0.041, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02, 0.005 / 0.491};
    double fixedDown[nSources] = {0.041, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.005 / 0.491};
    const char *reason[nSources] = {
        "The cut loses events to random pileup tracks, the same in both samples. The incoherent sample measures the data-MC mismatch of that loss (it fails the Barlow test: 4.1%). The coherent count of two failing pairs is consistent with that scale. Same uncertainty for both samples; the central value is not changed.",
        "Full difference of vr3, by decision. The Barlow test passes, but the shift has the same origin as in the incoherent sample, which fails it: R refitted and the pileup map rebuilt on the reduced sample (the vr distributions of data and MC agree).",
        "Nothing assigned. vz35 fails the formula only because its error shrinks with its value; the pairs it removes (3.7 where 2.2 are expected) are a 1 sigma change. vz100 passes.",
        "Barlow test of nhits15 and nhits25. Test the integral and each pT and y bin separately because track acceptance depends on momentum.",
        "Test chi2kk10 and chi2kk20 per bin and on the integral. The separate step 15 count sets the sample-wide upper uncertainty.",
        "Nothing assigned. The three BBC treatments (either side, both sides, no veto) agree within the test; what is left is covered by the error of eps_BBC.",
        "Take the larger shift of mass_narrow and mass_wide in each bin and separately on the integral. Pairs move between signal and sideband, so the subset test does not apply.",
        "Full difference of signal_template: the reconstructed mass distribution of the simulation in place of the Voigtian, in the fit for R and in the bin fits.",
        "Full difference, the larger of fitmax115 and fitmax110: the same events with another fit range.",
        "Full difference: 1-D bin fits against the sideband yield, same events, both with the nominal correction.",
        "Full difference, the larger of two alternatives to the nominal 1-D unfolding (3 iterations), same events: the 1-D bin by bin and the 2-D bin by bin. The 2-D alternative corrects the joint (pT,y) efficiency before projection.",
        "Nothing assigned. The shape only enters through R, and the bootstrap uncertainty of R is in the statistical error (step 5); bkg_power and bkg_linear are within it. The sqrt(q) shape is not used for coherent (efficiency turn-on at threshold, worse fit).",
        "Statistics of the pileup map (toy maps, bins independent) and the closure of its method, in quadrature (step 19).",
        "Full difference of ptshape_phi: the slope fitted to the phi data (step 13) in place of the rho slope, in the pT weight of the MC. Evaluate the same variation in each pT and y bin.",
        "No assignment. The MC is flat in rapidity; the fitted slope of the measured dsigma/dy, a = -1.24 +- 2.30, is compatible with flat, so a reweighting to it is not a known uncertainty. With the unfolding as nominal the rapidity weight does not enter the response of the pT spectrum at all.",
        "Incoherent production inside the coherent bins, from the combined fit (../combined/joint_fit.C), the larger of the exponential and the dipole form. One-sided: the coherent cross section can only be lower. No correction is applied.",
        "Error of the BBC veto efficiency from the Soding fits of rho0 (step 8).",
        "Largest difference among the four luminous-region fits (step 7).",
        "eps_PID = 1.00 - 0.02 from the count of pairs above the chi2_KK cut (step 15). The efficiency can only be lower, so the cross section only higher.",
        "PDG: 0.491 +- 0.005."};

    // values that are read from the chain
    double epsBbc = readParameter("output/nominal/bbc_efficiency/bbc_efficiency.root", "eps_bbc");
    double epsBbcErr = readParameter("output/nominal/bbc_efficiency/bbc_efficiency.root", "eps_bbc_err");
    double epsVz = readParameter("output/nominal/vz_efficiency/vz_efficiency.root", "eps_vz");
    double epsVzErr = readParameter("output/nominal/vz_efficiency/vz_efficiency.root", "eps_vz_err");
    fixedUp[kEpsBbc] = fixedDown[kEpsBbc] = epsBbcErr / epsBbc;
    fixedUp[kEpsVz] = fixedDown[kEpsVz] = epsVzErr / epsVz;

    // nominal cross sections: [0] dsigma/dpT, [1] dsigma/dpT^2, [2] dsigma/dy
    const char *observable[3] = {"dpt", "dpt2", "dy"};
    TH1D *hist[3];
    for (int o = 0; o < 3; o++)
    {
        hist[o] = crossSection("nominal", observable[o]);
        hist[o]->SetName(Form("dsigma_%s", observable[o]));
    }
    const int nPt = hist[0]->GetNbinsX(), nY = hist[2]->GetNbinsX();

    FILE *out = fopen(outDir + "systematics.txt", "w");
    if (!out) throw std::runtime_error("Cannot write systematics.txt");
    FILE *ptLog = PtSystematics::openLog(outDir);
    FILE *yLog = PtSystematics::openLog(outDir, true);
    double nominal, nominalError;
    integrated(hist[0], nominal, nominalError);
    fprintf(out, "# Systematic uncertainties, %s phi -> K+K-. Rules: header of systematics.C and ../SYSTEMATICS.md.\n", sampleTitle);
    fprintf(out, "# nominal method: yield %s, correction %s\n", nominalYield.Data(), nominalCorrection.Data());
    fprintf(out, "# Integrated cut tests: %.4f +- %.4f mb (bins in quadrature). The quoted statistical uncertainty in part 3 includes the common R term.\n\n", nominal, nominalError);
    fprintf(out, "PART 1: integrated variation tests\n%-20s %-20s %9s %12s %7s %-6s\n", "source", "variation", "Delta", "sigma_Delta", "ratio", "test");

    // ---------------------------------------------------------------------------------
    // Every source: integrated value upwards and downwards, and the value in every bin
    // ---------------------------------------------------------------------------------
    double up[nSources] = {}, down[nSources] = {};              // integrated, relative
    double upPt[nSources][10] = {}, downPt[nSources][10] = {};  // per pT bin, relative
    double upY[nSources][10] = {}, downY[nSources][10] = {};    // per y bin, relative
    if (nPt>10 || nY>10) throw std::runtime_error("Too many bins for the source tables");
    for (int k = 0; k < nSources; k++)
    {
        double assigned = 0;
        const bool local = PtSystematics::perBin(sourceTag[k]);
        std::vector<double> perBin(nPt, 0.), perY(nY, 0.);
        for (int v = 0; v < 3; v++)
        {
            TString variation = variations[k][v];
            if (variation == "") continue;
            double value, error;
            TH1D *varied = crossSection(variation, "dpt");
            integrated(varied, value, error);
            if (local)
            {
                PtSystematics::accumulate(ptLog, sourceTag[k], variation, hist[0], varied, perBin.data());
                TH1D *variedY = crossSection(variation, "dy");
                PtSystematics::accumulate(yLog, sourceTag[k], variation, hist[2], variedY, perY.data());
                delete variedY;
            }
            delete varied;
            double delta = value - nominal;
            double sigmaDelta = std::sqrt(std::abs(error * error - nominalError * nominalError));
            double ratio = sigmaDelta > 0 ? std::abs(delta) / sigmaDelta : 0;
            const char *test = "";
            if (treatment[k] == 0) test = sigmaDelta == 0 ? "no-test" : ratio <= 1 ? "pass" : ratio > 2 ? "FAIL" : "GREY";
            if (treatment[k] == 0 || treatment[k] == 1)
                assigned = std::max(assigned, PtSystematics::contribution(delta, sigmaDelta, treatment[k] == 0) / nominal);
            TString shownName = variation.BeginsWith("@") ? TString("@") + methodOf(variation) : variation;
            // No sigma_Delta for the same events analysed another way, for a sample that is not a subset,
            // and for the background shapes (the same events with another R). Vertex r is a cut variation:
            // its sigma_Delta and ratio are printed also where its full difference is assigned by decision.
            bool noTest = variation.BeginsWith("@") || TString(sourceName[k]) == "background shape" ||
                          (treatment[k] == 1 && TString(sourceName[k]) != "vertex r");
            if (treatment[k] == 1 && !noTest) test = "full";
            if (noTest) fprintf(out, "%-20s %-20s %+8.1f%%\n", sourceName[k], shownName.Data(), 100 * delta / nominal);
            else fprintf(out, "%-20s %-20s %+8.1f%% %11.1f%% %7.2f %-6s\n", sourceName[k], variation.Data(), 100 * delta / nominal, 100 * sigmaDelta / nominal, ratio, test);
        }
        up[k] = down[k] = assigned;
        if (treatment[k] == 2)
        {
            up[k] = fixedUp[k];
            down[k] = fixedDown[k];
        }
        if (treatment[k] == 3)
        {
            double mapStatistics = readParameter("output/nominal/pileup_uncertainty/pileup_uncertainty.root", "rel_map_stat_total");
            double method = readParameter("output/nominal/pileup_uncertainty/pileup_uncertainty.root", "rel_method_total");
            up[k] = down[k] = std::hypot(mapStatistics, method);
        }
        if (treatment[k] == 4) up[k] = down[k] = 0;
        for (int b = 0; b < nPt; b++)
        {
            upPt[k][b] = local ? perBin[b] : up[k];
            downPt[k][b] = local ? perBin[b] : down[k];
        }
        for (int b = 0; b < nY; b++)
        {
            upY[k][b] = local ? perY[b] : up[k];
            downY[k][b] = local ? perY[b] : down[k];
        }
        if (treatment[k] == 5) // overlap with the other sample: one-sided, per pT bin
        {
            TFile *fitFile = TFile::Open("../combined/output/joint_fit.root");
            if (!fitFile || fitFile->IsZombie())
            {
                printf("systematics.C: run ../combined/joint_fit.C first\n");
                exit(1);
            }
            TH1D *overlap = (TH1D *)fitFile->Get("overlap_coherent");
            double overlapTotal = ((TParameter<double> *)fitFile->Get("overlap_coherent_total"))->GetVal();
            up[k] = 0;
            down[k] = overlapTotal;
            for (int b = 0; b < nPt; b++)
            {
                upPt[k][b] = 0;
                downPt[k][b] = overlap->GetBinContent(b + 1);
            }
            for (int b = 0; b < nY; b++)
            {
                upY[k][b] = 0;
                downY[k][b] = overlapTotal;
            }
            fitFile->Close();
        }
    }

    // ---------------------------------------------------------------------------------
    // Totals: in quadrature, upwards and downwards
    // ---------------------------------------------------------------------------------
    double totalUp = 0, totalDown = 0, totalUpPt[10] = {0}, totalDownPt[10] = {0}, totalUpY[10] = {0}, totalDownY[10] = {0};
    fclose(ptLog);
    fclose(yLog);
    fprintf(out, "\nPART 2: integrated assignments (see pt_assignments.txt and y_assignments.txt for differential tests)\n%-20s %-13s %-9s %s\n", "source", "assigned", "treatment", "decision");
    const char *treatmentName[6] = {"Barlow", "full", "fixed", "pileup", "none", "overlap"};
    for (int k = 0; k < nSources; k++)
    {
        totalUp += up[k] * up[k];
        totalDown += down[k] * down[k];
        for (int b = 0; b < nPt; b++)
        {
            totalUpPt[b] += upPt[k][b] * upPt[k][b];
            totalDownPt[b] += downPt[k][b] * downPt[k][b];
        }
        for (int b = 0; b < nY; b++)
        {
            totalUpY[b] += upY[k][b] * upY[k][b];
            totalDownY[b] += downY[k][b] * downY[k][b];
        }
        if (up[k] == down[k]) fprintf(out, "%-20s %5.1f%%        %-9s %s\n", sourceName[k], 100 * up[k], treatmentName[treatment[k]], reason[k]);
        else fprintf(out, "%-20s +%.1f -%.1f%%   %-9s %s\n", sourceName[k], 100 * up[k], 100 * down[k], treatmentName[treatment[k]], reason[k]);
    }
    totalUp = std::sqrt(totalUp);
    totalDown = std::sqrt(totalDown);
    for (int b = 0; b < nPt; b++)
    {
        totalUpPt[b] = std::sqrt(totalUpPt[b]);
        totalDownPt[b] = std::sqrt(totalDownPt[b]);
    }
    for (int b = 0; b < nY; b++)
    {
        totalUpY[b] = std::sqrt(totalUpY[b]);
        totalDownY[b] = std::sqrt(totalDownY[b]);
    }
    // statistical error of the integrated result as the cross-section step gives it: there the part from R,
    // common to all bins, is added linearly over the bins (the Barlow tests above use the bins in quadrature)
    double statError = readParameter("output/nominal/cross_section/cross_section.root", "sigma_from_pt_" + methodOf("nominal") + "_err");
    fprintf(out, "\nPART 3: totals\n");
    fprintf(out, "%-20s +%.1f -%.1f%%   in quadrature\n", "TOTAL systematic", 100 * totalUp, 100 * totalDown);
    fprintf(out, "%-20s %5.1f%%\n", "statistical", 100 * statError / nominal);
    fprintf(out, "Global placeholders excluded from total: tracking efficiency %.1f%%, luminosity %.1f%%\n", 100 * globalTracking, 100 * globalLuminosity);
    fprintf(out, "\nresult: sigma = %.4f +- %.4f (stat) +%.4f -%.4f (syst) mb\n", nominal, statError, nominal * totalUp, nominal * totalDown);
    fprintf(out, "\nper bin, dsigma/dpT [mb/(GeV/c)]: value, statistical, systematic\n");
    for (int b = 1; b <= nPt; b++)
        fprintf(out, "  %6.3f - %6.3f   %9.4f +- %7.4f (stat) +%7.4f -%7.4f (syst)   [+%.1f -%.1f%%]\n", hist[0]->GetXaxis()->GetBinLowEdge(b), hist[0]->GetXaxis()->GetBinUpEdge(b),
                hist[0]->GetBinContent(b), hist[0]->GetBinError(b), hist[0]->GetBinContent(b) * totalUpPt[b - 1], hist[0]->GetBinContent(b) * totalDownPt[b - 1], 100 * totalUpPt[b - 1],
                100 * totalDownPt[b - 1]);
    fprintf(out, "per bin, dsigma/dpT^2 [mb/(GeV/c)^2]: value, statistical, systematic\n");
    for (int b = 1; b <= nPt; b++)
        fprintf(out, "  %6.4f - %6.4f   %9.4f +- %7.4f (stat) +%7.4f -%7.4f (syst)\n", hist[1]->GetXaxis()->GetBinLowEdge(b), hist[1]->GetXaxis()->GetBinUpEdge(b), hist[1]->GetBinContent(b),
                hist[1]->GetBinError(b), hist[1]->GetBinContent(b) * totalUpPt[b - 1], hist[1]->GetBinContent(b) * totalDownPt[b - 1]);
    fprintf(out, "per bin, dsigma/dy [mb]: value, statistical, systematic\n");
    for (int b = 1; b <= nY; b++)
        fprintf(out, "  %6.2f to %5.2f   %9.4f +- %7.4f (stat) +%7.4f -%7.4f (syst)   [+%.1f -%.1f%%]\n", hist[2]->GetXaxis()->GetBinLowEdge(b), hist[2]->GetXaxis()->GetBinUpEdge(b),
                hist[2]->GetBinContent(b), hist[2]->GetBinError(b), hist[2]->GetBinContent(b) * totalUpY[b - 1], hist[2]->GetBinContent(b) * totalDownY[b - 1], 100 * totalUpY[b - 1],
                100 * totalDownY[b - 1]);
    PtSystematics::writeSummary(out, outDir, false, hist, sourceTag, treatment, upPt, downPt, totalUpPt, totalDownPt);
    PtSystematics::writeSummary(out, outDir, true, hist, sourceTag, treatment, upY, downY, totalUpY, totalDownY);
    fclose(out);
    printf("%s: sigma = %.4f +- %.4f (stat) +%.4f -%.4f (syst) mb;  systematic +%.1f -%.1f%%\n", sampleTitle, nominal, statError, nominal * totalUp, nominal * totalDown, 100 * totalUp,
           100 * totalDown);

    // ---------------------------------------------------------------------------------
    // Histograms of every source, the main file and one file per source
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "systematics.root", "RECREATE");
    TGraphAsymmErrors *band[3];
    for (int o = 0; o < 3; o++)
    {
        band[o] = new TGraphAsymmErrors();
        band[o]->SetName(Form("dsigma_%s_syst", observable[o]));
        for (int b = 1; b <= hist[o]->GetNbinsX(); b++)
        {
            double x = hist[o]->GetBinCenter(b), y = hist[o]->GetBinContent(b), halfWidth = 0.3 * hist[o]->GetBinWidth(b);
            double relUp = o == 2 ? totalUpY[b - 1] : totalUpPt[b - 1], relDown = o == 2 ? totalDownY[b - 1] : totalDownPt[b - 1];
            band[o]->SetPoint(b - 1, x, y);
            band[o]->SetPointError(b - 1, halfWidth, halfWidth, y * relDown, y * relUp);
        }
        outFile->cd();
        hist[o]->Write();
        band[o]->Write();
    }
    for (int k = 0; k <= nSources; k++) // k == nSources: the total
    {
        TString tag = k < nSources ? sourceTag[k] : "total";
        TH1D *hUpPt = (TH1D *)hist[0]->Clone("rel_up_" + tag + "_pt");
        TH1D *hDownPt = (TH1D *)hist[0]->Clone("rel_down_" + tag + "_pt");
        TH1D *hUpY = (TH1D *)hist[2]->Clone("rel_up_" + tag + "_y");
        TH1D *hDownY = (TH1D *)hist[2]->Clone("rel_down_" + tag + "_y");
        TH1D *all[4] = {hUpPt, hDownPt, hUpY, hDownY};
        for (int h = 0; h < 4; h++)
        {
            all[h]->Reset();
            all[h]->SetYTitle("relative systematic uncertainty");
        }
        for (int b = 0; b < nPt; b++)
        {
            hUpPt->SetBinContent(b + 1, k < nSources ? upPt[k][b] : totalUpPt[b]);
            hDownPt->SetBinContent(b + 1, k < nSources ? downPt[k][b] : totalDownPt[b]);
        }
        for (int b = 0; b < nY; b++)
        {
            hUpY->SetBinContent(b + 1, k < nSources ? upY[k][b] : totalUpY[b]);
            hDownY->SetBinContent(b + 1, k < nSources ? downY[k][b] : totalDownY[b]);
        }
        outFile->cd();
        for (int h = 0; h < 4; h++) all[h]->Write();

        // the file of this source
        TFile *sourceFile = new TFile(outDir + "sources/" + tag + ".root", "RECREATE");
        hUpPt->Write("rel_up_pt");
        hDownPt->Write("rel_down_pt");
        hUpY->Write("rel_up_y");
        hDownY->Write("rel_down_y");
        TParameter<double>("up", k < nSources ? up[k] : totalUp).Write();
        TParameter<double>("down", k < nSources ? down[k] : totalDown).Write();
        if (k < nSources)
        {
            TParameter<int>("treatment", treatment[k]).Write();
            TNamed("decision", reason[k]).Write();
            TNamed("pt_rule", PtSystematics::rule(sourceTag[k],treatment[k])).Write();
            TNamed("y_rule", PtSystematics::rule(sourceTag[k],treatment[k],true)).Write();
            TNamed("source", sourceName[k]).Write();
            for (int o = 0; o < 3; o++) hist[o]->Write(Form("dsigma_%s_nominal", observable[o]));
            for (int v = 0; v < 3; v++)
            {
                TString variation = variations[k][v];
                if (variation == "") continue;
                TString label = variation;
                label.ReplaceAll("@", "");
                for (int o = 0; o < 3; o++)
                {
                    TH1D *varied = crossSection(variation, observable[o]);
                    sourceFile->cd();
                    varied->Write(Form("dsigma_%s_%s", observable[o], label.Data()));
                }
            }
        }
        sourceFile->Close();
    }
    outFile->cd();
    TParameter<double>("syst_up", totalUp).Write();
    TParameter<double>("syst_down", totalDown).Write();
    TParameter<double>("stat", statError / nominal).Write();
    TParameter<double>("sigma", nominal).Write();
    TParameter<double>("sigma_stat", statError).Write();

    // ---------------------------------------------------------------------------------
    // Plot: cross sections with the band; dsigma/dpT^2 in linear and in log scale
    // ---------------------------------------------------------------------------------
    TCanvas *canvas = new TCanvas("canvas", "", 1500, 1200);
    canvas->Divide(2, 2);
    int padObservable[4] = {0, 2, 1, 1}; // dpT, dy, dpT^2 linear, dpT^2 log
    for (int pad = 0; pad < 4; pad++)
    {
        canvas->cd(pad + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetBottomMargin(0.12);
        if (pad == 3) gPad->SetLogy();
        int o = padObservable[pad];
        TH1D *frame = (TH1D *)hist[o]->Clone(Form("frame%d", pad));
        frame->Reset();
        double maximum = 0, minimum = 1e9;
        for (int b = 1; b <= hist[o]->GetNbinsX(); b++)
        {
            double y = hist[o]->GetBinContent(b), e = std::max(hist[o]->GetBinError(b), band[o]->GetErrorYhigh(b - 1));
            maximum = std::max(maximum, y + e);
            minimum = std::min(minimum, y - e);
        }
        frame->GetYaxis()->SetTitleOffset(1.5);
        if (pad == 3) frame->GetYaxis()->SetRangeUser(std::max(0.3 * minimum, 1e-3 * maximum), 6 * maximum);
        else frame->GetYaxis()->SetRangeUser(0, 1.5 * maximum);
        frame->Draw("AXIS");
        band[o]->SetFillColorAlpha(kAzure + 2, 0.45);
        band[o]->SetLineColor(kAzure + 2);
        band[o]->Draw("E2 SAME");
        hist[o]->SetMarkerStyle(20);
        hist[o]->SetMarkerSize(1.1);
        hist[o]->SetLineColor(kBlack);
        hist[o]->Draw("E1 X0 SAME");
        TLegend *legend = new TLegend(0.45, 0.76, 0.88, 0.88);
        legend->SetBorderSize(0);
        legend->AddEntry(hist[o], "data, statistical", "pe");
        legend->AddEntry(band[o], "systematic", "f");
        legend->Draw();
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        if (pad == 0) text.DrawLatex(0.14, 0.92, Form("%s #phi #rightarrow K^{+}K^{-}, |y| < 0.5", sampleTitle));
        if (pad == 3) text.DrawLatex(0.14, 0.92, "log scale");
    }
    canvas->Print(outDir + "systematics_bands.pdf");
    canvas->Print(outDir + "systematics_bands.png");

    // ---------------------------------------------------------------------------------
    // Plot: every source on its own (the larger of its two sides)
    // ---------------------------------------------------------------------------------
    int nBars = nSources + 2;
    TH1D *bars = new TH1D("rel_sources", ";;relative uncertainty [%]", nBars, 0, nBars);
    for (int k = 0; k < nSources; k++)
    {
        bars->SetBinContent(nBars - k, 100 * std::max(up[k], down[k]));
        bars->GetXaxis()->SetBinLabel(nBars - k, sourceName[k]);
    }
    bars->SetBinContent(2, 100 * std::max(totalUp, totalDown));
    bars->GetXaxis()->SetBinLabel(2, "TOTAL systematic");
    bars->SetBinContent(1, 100 * statError / nominal);
    bars->GetXaxis()->SetBinLabel(1, "statistical");
    TCanvas *cBars = new TCanvas("cBars", "", 900, 900);
    cBars->SetLeftMargin(0.28);
    cBars->SetBottomMargin(0.10);
    cBars->SetGridx();
    bars->SetFillColor(kAzure + 2);
    bars->SetBarWidth(0.7);
    bars->SetBarOffset(0.15);
    bars->GetXaxis()->SetLabelSize(0.035);
    bars->SetMaximum(1.15 * bars->GetMaximum());
    bars->Draw("HBAR");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.035);
    text.DrawLatex(0.28, 0.92, Form("%s #phi, integrated uncertainties", sampleTitle));
    cBars->Print(outDir + "systematics_sources.pdf");
    cBars->Print(outDir + "systematics_sources.png");

    outFile->cd();
    bars->Write();
    outFile->Close();
}
