// Run from results/intermediate/:   root -l -b -q 'step08_bbc_efficiency.C("nominal")'
//
// STEP 8. BBC veto efficiency eps_bbc, from rho0 -> pi+ pi- in the pair pT region of this sample.
// (plots/events/BBC_veto.C with its helpers DiPion.h, VzFit.h, PlotStyle.h. Changes: the input
//  comes from inputs.h, everything is written into the output folder, the numbers are saved,
//  and two things follow cuts.h:
//    - the veto whose efficiency is measured is cutBbcVeto: 1 either side (a pair passes if
//      neither BBC side fired), 2 both sides (a pair passes unless both sides fired). With no
//      veto (0) the either-side numbers are made for information; the cross-section step then
//      uses eps_BBC = 1.
//    - the rho pairs are taken in the pair pT region of the sample, because the veto loss
//      grows with pair pT (data_analysis/incoherent_bbc_veto_study).
//  The coherent chain with the either-side veto is BBC_veto.C unchanged.)
//
// Reads
//   inputRhoUpcDst     trees uls_data, ls_data: di-pions from the UPCDst
// Writes, in output/<variation>/bbc_efficiency/
//   bbc_efficiency.root   TParameter<double>
//       eps_bbc, eps_bbc_err                  NOMINAL: from the fit yield without f_p
//       eps_bbc_rho_bw, eps_bbc_rho_bw_err    cross-check: from the rho Breit-Wigner yield
//       eps_bbc_count, eps_bbc_count_err      cross-check: direct ULS - LS count
//       and the three ULS - LS mass spectra BBC_veto_pre_h, BBC_veto_post_h, BBC_veto_rejected_h
//   eps_bbc_pt, eps_bbc_rho_bw_pt, eps_bbc_count_pt: TH1D of the independent fits
//   pt_bin1/ and pt_bin2/: same fit outputs as the full region. The scalar
//   eps_bbc above always refers to the integrated fit. No correction is applied here.
//   bbc_efficiency.txt    the three fits, the yields and the efficiencies
//   BBC_veto_*.pdf/.png   the plots of the original
//
// Method
// BBC veto efficiency from rho0 -> pi+ pi-: the modified Soding fit to the ULS - LS
// mass spectrum without the BBC veto, and separately for events passing and rejected by it.
// The efficiency is Y_pass / (Y_pass + Y_rejected); the two samples are disjoint, so their fit
// uncertainties are independent. Y_pass / Y_all is kept as a cross-check.
// Input and tree preselection as in step07_vz_efficiency.C (UPCDst rho -> pi pi trees).
#include "DiPion.h"
#include "TFile.h"
#include "TBox.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>
#include "cuts.h"
#include "inputs.h"

// Error of the integral of a fit component over [lo, hi] from the fit covariance:
// err^2 = g^T C g. Use the step 08 finite difference fallback directly:
// TF1::IntegralError can return NaN for narrow omega widths in these samples.
// Keep displacements small even when errors exceed the fitted width.
double IntegralErrorFromCovariance(TF1* component, double lo, double hi, const double* parameters,
                                   const TMatrixDSym& cov) {
  const int n = 10;
  double gradient[n], shifted[n];
  for (int i = 0; i < n; ++i) {
    gradient[i] = 0;
    double step = 0.001 * std::sqrt(cov(i, i));
    if (i == 1 || i == 6) step = std::min(step, 0.005 * parameters[i]);
    if (step <= 0) continue; // parameter without an error (at a limit): no contribution
    for (int j = 0; j < n; ++j) shifted[j] = parameters[j];
    shifted[i] = parameters[i] + step;
    component->SetParameters(shifted);
    const double up = component->Integral(lo, hi);
    shifted[i] = parameters[i] - step;
    component->SetParameters(shifted);
    const double down = component->Integral(lo, hi);
    gradient[i] = (up - down) / (2 * step);
  }
  component->SetParameters(parameters);
  double variance = 0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) variance += gradient[i] * cov(i, j) * gradient[j];
  if (!(variance >= 0 && std::isfinite(variance))) throw std::runtime_error("Invalid integral variance");
  return std::sqrt(variance);
}

struct SodingYield { double total, total_err, rho, rho_err; };

// Yields from the fit: everything but the remnant background over the fit range, and the rho
// Breit-Wigner from 2 m_pi to M_rho + 5 Gamma_rho (as in the paper).
SodingYield Yields(TF1* fit, const TFitResultPtr& result, TString name) {
  const double lo = fit->GetXmin(), hi = fit->GetXmax();
  const TMatrixDSym cov = result->GetCovarianceMatrix();
  TF1 signal(name + "_signal", SodingSignal, lo, hi, 10);
  TF1 rho(name + "_rho", SodingRho, 2 * kMpi, 2.0, 10);
  signal.SetParameters(fit->GetParameters());
  rho.SetParameters(fit->GetParameters());
  const double rho_hi = fit->GetParameter(0) + 5 * fit->GetParameter(1);
  const double total_err = IntegralErrorFromCovariance(&signal, lo, hi, fit->GetParameters(), cov);
  const double rho_err = IntegralErrorFromCovariance(&rho, 2 * kMpi + 1e-6, rho_hi, fit->GetParameters(), cov);
  return {signal.Integral(lo, hi), total_err, rho.Integral(2 * kMpi + 1e-6, rho_hi), rho_err};
}

// Keep the integrated selection and each analysis bin independent, including
// all fit starts. Use full precision for the alternative sqrt(0.05) split.
void FitBbcRange(TString variation, int bin) {
  const TString folder = bin ? TString::Format("bbc_efficiency/pt_bin%d",bin) : "bbc_efficiency";
  const TString outDir = outputDir(variation, folder);
  const double low = bin ? ptEdges[bin-1] : cutPairPtMin;
  const double high = bin ? ptEdges[bin] : cutPairPtMax;
  // As in incoherent step 08, no TofMult cut because TOF activity correlates with the BBC.
  TString kNoVeto = "P_pair_n_tof_matched>=1&&abs(P_kaon1_nsigma_pion)<3&&abs(P_kaon2_nsigma_pion)<3";
  kNoVeto += TString::Format("&&P_phi_pt>%.17g&&P_phi_pt<=%.17g&&abs(P_phi_rapidity)<%g", low, high, cutPairYMax);
  std::vector<TString> kSelectionLines = {
    "2 primary tracks",
    "N_{TOF match} #geq 1, |n#sigma_{#pi}| < 3",
    TString::Format("%.5g < p_{T}^{#pi#pi} #leq %.5g GeV/c, |y| < %g", low, high, cutPairYMax)};
  TString kVeto, kRejected;
  const double scanRapidityMax = cutPairYMax; // range of the efficiency-against-rapidity plot
  const bool bothSides = cutBbcVeto == 2; // otherwise the either-side veto (also when there is no veto)
  if (bothSides) {
    kVeto = "&&!(P_pair_BBC_Veto_East!=0&&P_pair_BBC_Veto_West!=0)";    // passes unless both sides fired
    kRejected = "&&(P_pair_BBC_Veto_East!=0&&P_pair_BBC_Veto_West!=0)";
  } else {
    kVeto = "&&P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0";       // passes if neither side fired
    kRejected = "&&!(P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0)";
  }
  const TString vetoName = bothSides ? "both-sides BBC veto" : "either-side BBC veto";

  // ---------------------------------------------------------------------------------
  // Output folder for the helpers (VzFit.h), input trees, summary file
  // ---------------------------------------------------------------------------------
  plotDir = outDir;
  std::unique_ptr<TFile> file(TFile::Open(inputRhoUpcDst, "READ"));
  if (!file || file->IsZombie()) throw std::runtime_error("Cannot open rho UPCDst");
  TTree* uls_tree = dynamic_cast<TTree*>(file->Get("uls_data"));
  TTree* ls_tree = dynamic_cast<TTree*>(file->Get("ls_data"));
  if (!uls_tree || !ls_tree) throw std::runtime_error("Missing rho trees");
  gStyle->SetPalette(kBird);

  FILE* summary = fopen(outDir + "bbc_efficiency.txt", "w");
  fprintf(summary, "# %s BBC veto efficiency from rho0 -> pi+ pi-, variation %s\n", sampleName, variation.Data());
  fprintf(summary, "# veto: %s%s\n", vetoName.Data(), cutBbcVeto == 0 ? " (for information: this variation has no BBC veto)" : "");
  fprintf(summary, "# rho selection: %s\n", kNoVeto.Data());

  PlotStyle::Options opt;
  opt.title = "Au+Au, Run 19";
  opt.subtitle = "#sqrt{s_{NN}} = 200 GeV";

  // ---------------------------------------------------------------------------------
  // Soding fits of the three samples: no veto, passing the veto, rejected by the veto
  // ---------------------------------------------------------------------------------
  const double plot_lo = 0.5, lo = 0.6, hi = 1.2; // shown from plot_lo, fitted from lo
  const TString cut[3] = {kNoVeto, kNoVeto + kVeto, kNoVeto + kRejected};
  const TString note[3] = {"ZDCMB, no BBC veto", "ZDCMB, " + vetoName, "ZDCMB, rejected by the veto"};
  const TString name[3] = {"BBC_veto_pre", "BBC_veto_post", "BBC_veto_rejected"};
  TH1D* spectrum[3];
  SodingYield yield[3];
  TFitResultPtr results[3];
  TString limits[3];
  printf("rho pair pT (%.9g, %.9g] GeV/c\n", low, high);
  printf("%-18s %-9s %-15s %-15s %-15s %-15s %-15s %s\n", "sample", "chi2/ndf", "M_rho [GeV]",
         "G_rho [GeV]", "B/A", "C/A", "G_w [MeV]", "phi_w");
  fprintf(summary, "%-18s %-9s %-15s %-15s %-15s %-15s %-15s %s\n", "sample", "chi2/ndf", "M_rho [GeV]",
          "G_rho [GeV]", "B/A", "C/A", "G_w [MeV]", "phi_w");
  for (int i = 0; i < 3; ++i) {
    spectrum[i] = MassSpectrum(uls_tree, ls_tree, cut[i], name[i] + "_h", plot_lo, hi);
    TF1* fit = new TF1(name[i] + "_fit", SodingFull, lo, hi, 10);
    const TFitResultPtr result = FitSoding(spectrum[i], fit);
    if (!result.Get() || !result->IsValid() || result->CovMatrixStatus() < 2)
      throw std::runtime_error("Invalid Soding fit for " + name[i]);
    results[i] = result;
    const char* labels[] = {"M_rho", "Gamma_rho", "A", "B", "C", "M_omega", "Gamma_omega", "phase", "p0", "p1"};
    for (int j = 0; j < 10; ++j) {
      double lower, upper;
      fit->GetParLimits(j, lower, upper);
      if (upper <= lower) continue;
      const double value = fit->GetParameter(j);
      if (std::min(value - lower, upper - value) < 1e-5 * (upper - lower))
        limits[i] += TString::Format(" %s=%.6g", labels[j], value);
    }
    yield[i] = Yields(fit, result, name[i]);
    const TMatrixDSym cov = result->GetCovarianceMatrix();
    const auto ba = AmplitudeRatio(fit, cov, 3), ca = AmplitudeRatio(fit, cov, 4);
    const TString line1 = TString::Format(
           "%-18s %4.1f/%-4d %.4f+-%.4f  %.4f+-%.4f  %+.3f+-%.3f  %.3f+-%.3f  %4.1f+-%4.1f  %.2f+-%.2f\n",
           name[i].Data(), fit->GetChisquare(), fit->GetNDF(), fit->GetParameter(0), fit->GetParError(0),
           fit->GetParameter(1), fit->GetParError(1), ba.first, ba.second, ca.first, ca.second,
           1000 * fit->GetParameter(6), 1000 * fit->GetParError(6), fit->GetParameter(7), fit->GetParError(7));
    const TString line2 = TString::Format("%-18s yield(all - f_p) = %.0f +- %.0f, rho BW = %.0f +- %.0f\n", "",
           yield[i].total, yield[i].total_err, yield[i].rho, yield[i].rho_err);
    printf("%s%s", line1.Data(), line2.Data());
    fprintf(summary, "%s%s", line1.Data(), line2.Data());

    PlotStyle::Options opt_fit = opt;
    opt_fit.width = 1300; // room for the pT and rapidity bounds
    opt_fit.note = note[i];
    DrawSodingFit(spectrum[i], fit, opt_fit, {
      TString::Format("M_{#rho} = %.4f, #Gamma_{#rho} = %.3f GeV/c^{2}", fit->GetParameter(0), fit->GetParameter(1)),
      TString::Format("#Gamma_{#omega} = %.1f MeV/c^{2}, #chi^{2}/ndf = %.0f/%d", 1000 * fit->GetParameter(6),
                      fit->GetChisquare(), fit->GetNDF()),
      TString::Format("Yield (all #minus f_{p}) = %.0f #pm %.0f", yield[i].total, yield[i].total_err),
      TString::Format("#rho^{0} BW yield = %.0f #pm %.0f", yield[i].rho, yield[i].rho_err)},
      kSelectionLines, name[i]);
  }

  // ---------------------------------------------------------------------------------
  // Efficiency from the disjoint pass / rejected samples, with independent uncertainties.
  // ---------------------------------------------------------------------------------
  auto Split = [](double pass, double pass_err, double rej, double rej_err) {
    const double sum = pass + rej;
    return std::make_pair(pass / sum, std::hypot(rej * pass_err, pass * rej_err) / (sum * sum));
  };
  const auto eff_total = Split(yield[1].total, yield[1].total_err, yield[2].total, yield[2].total_err);
  const auto eff_rho = Split(yield[1].rho, yield[1].rho_err, yield[2].rho, yield[2].rho_err);
  // Direct ULS - LS count over the fit range, with its statistical uncertainty.
  auto Count = [&](TH1D* h, double& err) {
    return h->IntegralAndError(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6), err, "width");
  };
  double count_err[3], count[3];
  for (int i = 0; i < 3; ++i) count[i] = Count(spectrum[i], count_err[i]);
  const auto eff_count = Split(count[1], count_err[1], count[2], count_err[2]);
  printf("BBC veto efficiency, pass / (pass + rejected):\n");
  printf("  yield(all - f_p) %.4f +- %.4f | rho BW %.4f +- %.4f | ULS-LS count %.4f +- %.4f\n",
         eff_total.first, eff_total.second, eff_rho.first, eff_rho.second, eff_count.first, eff_count.second);
  printf("cross-check, pass / all: yield(all - f_p) %.4f | rho BW %.4f | count %.4f; "
         "closure (pass + rejected) / all: %.4f\n",
         yield[1].total / yield[0].total, yield[1].rho / yield[0].rho, count[1] / count[0],
         (yield[1].total + yield[2].total) / yield[0].total);

  // The same in the summary, with more digits.
  fprintf(summary, "\nBBC veto efficiency, pass / (pass + rejected):\n");
  fprintf(summary, "eps_bbc        = %.6f +- %.6f   yield(all - f_p), NOMINAL\n", eff_total.first, eff_total.second);
  fprintf(summary, "eps_bbc_rho_bw = %.6f +- %.6f   rho Breit-Wigner yield\n", eff_rho.first, eff_rho.second);
  fprintf(summary, "eps_bbc_count  = %.6f +- %.6f   direct ULS - LS count, %.1f < M < %.1f GeV/c^2\n", eff_count.first,
          eff_count.second, lo, hi);
  fprintf(summary, "cross-check, pass / all: yield(all - f_p) %.4f | rho BW %.4f | count %.4f; "
          "closure (pass + rejected) / all: %.4f\n",
          yield[1].total / yield[0].total, yield[1].rho / yield[0].rho, count[1] / count[0],
          (yield[1].total + yield[2].total) / yield[0].total);
  for (int i = 0; i < 3; ++i) {
    const auto& r = results[i];
    fprintf(summary, "# %s status %d, cov %d, chi2 probability %.4g, at limits:%s\n", name[i].Data(),
            r->Status(), r->CovMatrixStatus(), r->Prob(), limits[i].IsNull() ? " none" : limits[i].Data());
  }
  fclose(summary);

  // ---------------------------------------------------------------------------------
  // Spectra without and with the veto on one canvas.
  // ---------------------------------------------------------------------------------
  PlotStyle::Options opt_cmp = opt;
  opt_cmp.note = "ZDCMB, ULS #minus LS";
  opt_cmp.xlabel = "M_{#pi#pi} [GeV/c^{2}]";
  opt_cmp.ylabel = "dN/dM_{#pi#pi} [(GeV/c^{2})^{-1}]";
  opt_cmp.showEntries = false;
  opt_cmp.markerSize = 0.8; // dense spectrum
  opt_cmp.headroom = 1.8; // room for the selection lines above the rho peak
  TCanvas* c_cmp = PlotStyle::Draw({
    {spectrum[0], "No BBC veto", "E1", -1, 1},
    {spectrum[1], "BBC veto", "E1", -1, 1}
  }, opt_cmp);
  if (!c_cmp) throw std::runtime_error("Cannot draw BBC spectra");
  DrawLines(kSelectionLines, opt.annotationX, BelowNote(opt));
  DrawLines({TString::Format("#varepsilon_{BBC} (all #minus f_{p}) = %.3f #pm %.3f", eff_total.first, eff_total.second),
             TString::Format("#varepsilon_{BBC} (#rho^{0} BW) = %.3f #pm %.3f", eff_rho.first, eff_rho.second),
             TString::Format("#varepsilon_{BBC} (ULS #minus LS) = %.3f #pm %.3f", eff_count.first, eff_count.second)},
            opt.legendX1 + 0.05, opt.legendY2 - 0.051 * 2 - 0.02);
  c_cmp->Print(outDir + "BBC_veto_compare.png");
  c_cmp->Print(outDir + "BBC_veto_compare.pdf");

  // ---------------------------------------------------------------------------------
  // Efficiency vs M_pipi and rapidity in the rho window, from ULS - LS counts with binomial
  // uncertainties. The counts include remnant background, which the veto removes preferentially,
  // so they sit slightly below the fit-based nominal value; flatness is judged against the
  // integrated count (dashed line).
  // ---------------------------------------------------------------------------------
  if (bin == 0) {
    const TString window = "&&P_phi_mass>0.6&&P_phi_mass<0.95";
    auto Pairs = [&](TString c) {
      TString u = c, l = c;
      u.ReplaceAll("P_", "uls_");
      l.ReplaceAll("P_", "ls_");
      return double(uls_tree->GetEntries(u)) - double(ls_tree->GetEntries(l));
    };
    const double window_eff = Pairs(kNoVeto + window + kVeto) / Pairs(kNoVeto + window);
    struct Scan { TString name, var, xlabel; std::vector<double> edges; };
    std::vector<double> rapidityEdges; // 8 bins over the rapidity range of the sample
    for (int i = 0; i <= 8; ++i) rapidityEdges.push_back(-scanRapidityMax + i * scanRapidityMax / 4);
    // y range of the two plots: the one of BBC_veto.C, moved when the efficiency is elsewhere
    double scanLow = 0.70, scanHigh = 0.95;
    if (window_eff < 0.76 || window_eff > 0.90) {
      scanLow = window_eff - 0.13;
      scanHigh = std::max(window_eff + 0.12, eff_total.first + eff_total.second + 0.16);
    }
    const Scan scans[2] = {
      {"BBC_veto_eff_mass", "P_phi_mass", "M_{#pi#pi} [GeV/c^{2}]", {0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95}},
      {"BBC_veto_eff_rapidity", "P_phi_rapidity", "y_{#pi#pi}", rapidityEdges}};
    for (const Scan& scan : scans) {
      TH1D* eff = new TH1D(scan.name + "_h", "", scan.edges.size() - 1, scan.edges.data());
      for (int bin = 1; bin <= eff->GetNbinsX(); ++bin) {
        const TString range = TString::Format("&&%s>=%g&&%s<%g", scan.var.Data(), eff->GetBinLowEdge(bin),
                                              scan.var.Data(), eff->GetBinLowEdge(bin + 1));
        const double all = Pairs(kNoVeto + window + range), pass = Pairs(kNoVeto + window + range + kVeto);
        const double e = pass / all;
        eff->SetBinContent(bin, e);
        eff->SetBinError(bin, std::sqrt(e * (1 - e) / all));
      }
      PlotStyle::Options opt_e = opt;
      opt_e.note = "ZDCMB, ULS #minus LS";
      opt_e.xlabel = scan.xlabel;
      opt_e.ylabel = "#varepsilon_{BBC}";
      opt_e.showEntries = false;
      opt_e.YRange(scanLow, scanHigh);
      TCanvas* c_e = PlotStyle::Draw({{eff, "ULS #minus LS count per bin", "E1", kBlack}}, opt_e);
      if (!c_e) throw std::runtime_error("Cannot draw BBC cross-check");
      c_e->cd();
      const double x0 = eff->GetXaxis()->GetXmin(), x1 = eff->GetXaxis()->GetXmax();
      TBox* band = new TBox(x0, eff_total.first - eff_total.second, x1, eff_total.first + eff_total.second);
      band->SetFillColorAlpha(PlotStyle::Color(1), 0.25);
      band->SetLineWidth(0);
      band->Draw();
      TLine* nominal = new TLine(x0, eff_total.first, x1, eff_total.first);
      nominal->SetLineColor(PlotStyle::Color(1));
      nominal->SetLineWidth(3);
      nominal->Draw();
      TLine* counted = new TLine(x0, window_eff, x1, window_eff);
      counted->SetLineColor(kGray + 2);
      counted->SetLineStyle(2);
      counted->SetLineWidth(2);
      counted->Draw();
      eff->SetLineWidth(3); // redraw on top of the band, in the legend style
      eff->SetLineColor(kBlack);
      eff->SetMarkerColor(kBlack);
      eff->SetMarkerStyle(20);
      eff->SetMarkerSize(0.9);
      eff->Draw("E1 SAME");
      TLegend* legend = nullptr;
      for (TObject* obj : *c_e->GetListOfPrimitives())
        if ((legend = dynamic_cast<TLegend*>(obj))) break;
      if (legend) {
        legend->SetY1NDC(opt.legendY2 - 0.051 * 3);
        legend->AddEntry(nominal, TString::Format("Nominal %.3f #pm %.3f", eff_total.first, eff_total.second), "l");
        legend->AddEntry(counted, TString::Format("Count, 0.6 < M_{#pi#pi} < 0.95: %.3f", window_eff), "l");
      }
      std::vector<TString> lines = kSelectionLines;
      lines.push_back("0.60 < M_{#pi#pi} < 0.95 GeV/c^{2}");
      DrawLines(lines, opt.annotationX, BelowNote(opt));
      c_e->Print(outDir + scan.name + ".png");
      c_e->Print(outDir + scan.name + ".pdf");
    }
  }

  // ---------------------------------------------------------------------------------
  // Save: the efficiency (nominal and the two cross-checks) and the three mass spectra
  // ---------------------------------------------------------------------------------
  TFile out(outDir + "bbc_efficiency.root", "RECREATE");
  if (out.IsZombie()) throw std::runtime_error("Cannot write BBC output");
  TParameter<double>("eps_bbc", eff_total.first).Write();
  TParameter<double>("eps_bbc_err", eff_total.second).Write();
  TParameter<double>("eps_bbc_rho_bw", eff_rho.first).Write();
  TParameter<double>("eps_bbc_rho_bw_err", eff_rho.second).Write();
  TParameter<double>("eps_bbc_count", eff_count.first).Write();
  TParameter<double>("eps_bbc_count_err", eff_count.second).Write();
  for (int i = 0; i < 3; ++i) {
    spectrum[i]->Write();
    results[i]->Write(name[i] + "_result");
  }
  out.Close();
}

void step08_bbc_efficiency(TString variation = "nominal") {
  setCuts(variation);
  const TString outDir = outputDir(variation, "bbc_efficiency");
  for (int bin = 0; bin <= nPtBins; ++bin) FitBbcRange(variation, bin);

  // Check pass + rejected = pre, and sum of the disjoint bins = integrated,
  // including underflow, overflow and the statistical variances.
  TFile output(outDir + "bbc_efficiency.root", "UPDATE");
  const TString keys[] = {"eps_bbc", "eps_bbc_rho_bw", "eps_bbc_count"};
  const TString mass[] = {"BBC_veto_pre_h", "BBC_veto_post_h", "BBC_veto_rejected_h"};
  TH1D *values[3], *sum[3];
  for (int i = 0; i < 3; ++i) {
    values[i] = new TH1D(keys[i] + "_pt", ";pair p_{T} [GeV/c];#varepsilon_{BBC}", nPtBins, ptEdges);
    sum[i] = (TH1D*)output.Get<TH1D>(mass[i])->Clone(mass[i] + "_sum");
    sum[i]->Reset();
  }
  auto check = [](TH1D* a, TH1D* b, TH1D* c = nullptr) {
    for (int j = 0; j <= a->GetNbinsX()+1; ++j) {
      double diff = a->GetBinContent(j) - b->GetBinContent(j) - (c ? c->GetBinContent(j) : 0.);
      double var = std::pow(a->GetBinError(j),2) - std::pow(b->GetBinError(j),2) - (c ? std::pow(c->GetBinError(j),2) : 0.);
      if (std::abs(diff) > 1e-7 || std::abs(var) > 1e-5) throw std::runtime_error("BBC mass spectra do not close");
    }
  };
  for (int bin = 1; bin <= nPtBins; ++bin) {
    TFile input(outDir + TString::Format("pt_bin%d/bbc_efficiency.root",bin));
    if (input.IsZombie()) throw std::runtime_error("Missing BBC bin output");
    check(input.Get<TH1D>(mass[0]), input.Get<TH1D>(mass[1]), input.Get<TH1D>(mass[2]));
    for (int i = 0; i < 3; ++i) {
      values[i]->SetBinContent(bin, input.Get<TParameter<double>>(keys[i])->GetVal());
      values[i]->SetBinError(bin, input.Get<TParameter<double>>(keys[i]+"_err")->GetVal());
      sum[i]->Add(input.Get<TH1D>(mass[i]));
    }
  }
  output.cd();
  FILE* summary = fopen(outDir + "bbc_efficiency.txt", "a");
  fprintf(summary, "\n# Independent fits in pair pT bins, pass / (pass + rejected)\n");
  fprintf(summary, "# pT (GeV/c)              all - f_p             rho BW                ULS - LS count\n");
  for (int bin = 1; bin <= nPtBins; ++bin) {
    fprintf(summary, "(%.8g, %.8g] ", ptEdges[bin-1], ptEdges[bin]);
    for (auto h : values) fprintf(summary, "  %.6f +- %.6f", h->GetBinContent(bin), h->GetBinError(bin));
    fprintf(summary, "\n");
  }
  for (int i = 0; i < 3; ++i) {
    check(output.Get<TH1D>(mass[i]), sum[i]);
    values[i]->Write();
  }
  fclose(summary);
  printf("BBC mass spectra and variances close for the charge-subtracted pass/rejected and pT partitions.\n");
}
