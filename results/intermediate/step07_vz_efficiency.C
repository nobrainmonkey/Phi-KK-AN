// Run from results/intermediate/:   root -l -b -q 'step07_vz_efficiency.C("nominal")'
//
// STEP 7. Vertex efficiency eps_vz and the in-time luminous region, from coherent di-pions with a
// TOF match (in time, no out-of-time pileup).
// (Copy of plots/events/vz_pion.C with its helpers VzFit.h, DiPion.h, PlotStyle.h. Changes: the
//  input comes from inputs.h, the vertex window from cuts.h, everything is written into the
//  output folder, and the numbers are saved.)
//
// Reads
//   inputRhoUpcDst     trees uls_data, ls_data: di-pions from the UPCDst
// Writes, in output/<variation>/vz_efficiency/
//   vz_efficiency.root   TParameter<double>
//       lum_mu1, lum_sigma1, lum_mu2, lum_sigma2, lum_w2   the in-time luminous region: double
//                        Gaussian fitted to ULS - LS without a Vr cut (w2 = area fraction of the
//                        wide Gaussian). The MC vertex weight (step 11) uses this function.
//       eps_vz           fraction of that function inside the vertex window of cuts.h (f_both)
//       eps_vz_err       spread among the variations: the largest |f - eps_vz| over f_both and
//                        f_count of the four fits (ULS, ULS - LS) x (no Vr cut, Vr < 3 cm)
//       and the two fitted histograms vz_pion_fit_uls_h, vz_pion_fit_sub_h
//   vz_efficiency.txt    the mass fit, the vx / vy fits, the four vz fits, eps_vz
//   vz_pion_*.pdf/.png, vx_pion_vr3.pdf, vy_pion_vr3.pdf     the plots of the original
//
// Method
//   1. Select coherent di-pions (selection below) and check with the mass spectrum (Soding fit
//      to ULS - LS) that the sample is rho dominated.
//   2. Fit the vz distribution (5 cm bins, |vz| < 190 cm) with two Gaussians, four times:
//      ULS and ULS - LS, without a Vr cut and with Vr < 3 cm.
//   3. Fractions inside the window kVzLow <= vz <= kVzHigh (from cuts.h):
//          f_narrow  narrow Gaussian only
//          f_both    both Gaussians:  (1 - w2) F(mu1, sigma1) + w2 F(mu2, sigma2)
//          f_count   direct count of the histogram
//      eps_vz = f_both of ULS - LS without a Vr cut.
//   The cuts that define the di-pion sample (and Vr < 3 cm of the cross-check) are those of the
//   original, not the phi cuts of cuts.h. Only the vertex window comes from cuts.h.
//
// Di-pion version of vz.C, from the UPCDst rho -> pi pi trees (uls_data, ls_data).
// Tree preselection (analysis_definition in the file): trigger 700001, bad runs removed,
// exactly two primary tracks on one vertex, x2pipi < 50, pion pT < 1 GeV/c,
// 0.5 < M < 1.3 GeV/c^2, pair pT < 1 GeV/c. Branch names keep the phi/kaon labels.
// Coordinates are the pair vertex (phi_vx/vy/vz); vr is about (0,0).
#include "DiPion.h"
#include "TFile.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>
#include "cuts.h"
#include "inputs.h"

// Di-pion selection added here ("P" is replaced by uls / ls):
// The BBC veto of cuts.h (cutBbcVeto) is put in front in the main function, after setCuts.
TString kSelection =
  "P_pair_TofMult<=6&&P_pair_n_tof_matched>=1"             // >= 1 TOF-matched track
  "&&abs(P_kaon1_nsigma_pion)<3&&abs(P_kaon2_nsigma_pion)<3" // pion dE/dx
  "&&P_phi_pt<0.1";                                        // coherent region
const TString kMassWindow = "&&P_phi_mass>0.6&&P_phi_mass<0.95"; // around the rho pole
const TString kVr = "sqrt(P_phi_vx*P_phi_vx+P_phi_vy*P_phi_vy)";

// Selection as printed on the plots.
const std::vector<TString> kSelectionLines = {
  "2 primary tracks",
  "TofMult #leq 6, N_{TOF match} #geq 1",
  "|n#sigma_{#pi}| < 3, BBC veto",
  "p_{T}^{#pi#pi} < 0.1 GeV/c"};
std::vector<TString> WithMassWindow() {
  std::vector<TString> lines = kSelectionLines;
  lines.push_back("0.60 < M_{#pi#pi} < 0.95 GeV/c^{2}");
  return lines;
}

// The summary file (vz_efficiency.txt), opened in the macro; every printed line goes there too.
FILE* summaryFile = nullptr;

// Mass spectrum of the selected di-pions (no vertex or mass-window cut): ULS vs LS,
// and the Soding fit to ULS - LS, to show the sample is rho dominated.
void FitMass(TTree* uls_tree, TTree* ls_tree, PlotStyle::Options opt) {
  const double plot_lo = 0.5, lo = 0.6, hi = 1.2; // shown from plot_lo, fitted from lo
  const int nbins = std::lround((hi - plot_lo) / 0.01);
  TH1D* uls = new TH1D("mass_uls", "", nbins, plot_lo, hi);
  TH1D* ls = new TH1D("mass_ls", "", nbins, plot_lo, hi);
  Project(uls_tree, "uls", uls, "P_phi_mass", kSelection);
  Project(ls_tree, "ls", ls, "P_phi_mass", kSelection);
  uls->Sumw2();
  ls->Sumw2();

  // ULS and LS on one canvas.
  opt.xlabel = "M_{#pi#pi} [GeV/c^{2}]";
  opt.ylabel = "Pairs / 10 MeV/c^{2}";
  opt.logY = true;
  TCanvas* c_ls = PlotStyle::Draw({{uls, "ULS"}, {ls, "LS"}}, opt);
  if (!c_ls) return;
  DrawLines(kSelectionLines, opt.legendX1 + 0.05, opt.legendY2 - 0.051 * 2 - 0.02);
  c_ls->Print(plotDir + "vz_pion_mass.png");
  c_ls->Print(plotDir + "vz_pion_mass.pdf");

  // Soding fit to ULS - LS.
  TH1D* sub = MassSpectrum(uls_tree, ls_tree, kSelection, "mass_sub", plot_lo, hi);
  TF1* fit = new TF1("mass_fit", SodingFull, lo, hi, 10);
  FitSoding(sub, fit);

  // Composition inside the mass window used for the vz study.
  const double wlo = 0.6, whi = 0.95;
  const int b1 = uls->FindBin(wlo + 1e-6), b2 = uls->FindBin(whi - 1e-6);
  const double n_uls = uls->Integral(b1, b2), n_ls = ls->Integral(b1, b2);
  const double n_fp = fit->GetParameter(8) * (whi - wlo) +
                      0.5 * fit->GetParameter(9) * (whi*whi - wlo*wlo); // dN/dM integral
  const double purity = 1 - (n_ls + n_fp) / n_uls;
  const TString line = TString::Format(
         "mass fit: chi2/ndf=%.1f/%d M_rho=%.4f G_rho=%.4f B/A=%.3f C/A=%.3f M_w=%.4f G_w=%.4f phi=%.2f"
         " | window %.2f-%.2f: ULS=%.0f LS=%.0f f_p=%.0f purity=%.4f\n",
         fit->GetChisquare(), fit->GetNDF(), fit->GetParameter(0), fit->GetParameter(1),
         fit->GetParameter(3) / fit->GetParameter(2), fit->GetParameter(4) / fit->GetParameter(2),
         fit->GetParameter(5), fit->GetParameter(6), fit->GetParameter(7),
         wlo, whi, n_uls, n_ls, n_fp, purity);
  printf("%s", line.Data());
  fprintf(summaryFile, "%s", line.Data());

  // The fit plot with its components.
  DrawSodingFit(sub, fit, opt, {
    TString::Format("M_{#rho} = %.4f, #Gamma_{#rho} = %.3f GeV/c^{2}", fit->GetParameter(0), fit->GetParameter(1)),
    TString::Format("#Gamma_{#omega} = %.1f MeV/c^{2}, #chi^{2}/ndf = %.0f/%d", 1000 * fit->GetParameter(6),
                    fit->GetChisquare(), fit->GetNDF()),
    TString::Format("%.2f < M_{#pi#pi} < %.2f GeV/c^{2}:", wlo, whi),
    TString::Format("N_{LS}/N_{ULS} = %.4f", n_ls / n_uls),
    TString::Format("1 #minus (N_{LS}+f_{p})/N_{ULS} = %.4f", purity)},
    kSelectionLines, "vz_pion_mass_fit");
}

void step07_vz_efficiency(TString variation = "nominal") {
  setCuts(variation);
  TString outDir = outputDir(variation, "vz_efficiency");
  kSelection = bbcVetoString() + "&&" + kSelection; // BBC veto of cuts.h

  // ---------------------------------------------------------------------------------
  // Settings for the helpers (VzFit.h): the output folder and the vertex window of cuts.h
  // ---------------------------------------------------------------------------------
  plotDir = outDir;
  kVzLow = cutVzCentre - cutVzHalfWidth;
  kVzHigh = cutVzCentre + cutVzHalfWidth;
  // The window as written on the fit plots: "|v_{z}+5|#leq45" for the nominal cuts.
  TString centreText = "";
  if (cutVzCentre < 0) centreText = TString::Format("+%g", -cutVzCentre);
  if (cutVzCentre > 0) centreText = TString::Format("#minus%g", cutVzCentre);
  kVzWindowLabel = TString::Format("|v_{z}%s|#leq%g", centreText.Data(), cutVzHalfWidth);

  // ---------------------------------------------------------------------------------
  // Input trees and the summary file
  // ---------------------------------------------------------------------------------
  std::unique_ptr<TFile> file(TFile::Open(inputRhoUpcDst, "READ"));
  TTree* uls_tree = dynamic_cast<TTree*>(file->Get("uls_data"));
  TTree* ls_tree = dynamic_cast<TTree*>(file->Get("ls_data"));
  gStyle->SetPalette(kBird);

  summaryFile = fopen(outDir + "vz_efficiency.txt", "w");
  fprintf(summaryFile, "# %s vertex efficiency from TOF-matched coherent di-pions, variation %s\n", sampleName, variation.Data());
  fprintf(summaryFile, "# vertex window %g <= vz <= %g cm\n", kVzLow, kVzHigh);

  const TString selection = kSelection + kMassWindow;

  PlotStyle::Options opt;
  opt.title = "Au+Au, Run 19";
  opt.subtitle = "#sqrt{s_{NN}} = 200 GeV";
  opt.note = "ZDCMB";

  // ---------------------------------------------------------------------------------
  // Mass spectrum of the sample
  // ---------------------------------------------------------------------------------
  FitMass(uls_tree, ls_tree, opt);

  // ---------------------------------------------------------------------------------
  // vr of the pair vertex: All / ULS / LS.
  // ---------------------------------------------------------------------------------
  TH1D* vr_uls = new TH1D("vr_uls", "", 150, 0, 15);
  TH1D* vr_ls = new TH1D("vr_ls", "", 150, 0, 15);
  Project(uls_tree, "uls", vr_uls, kVr, selection);
  Project(ls_tree, "ls", vr_ls, kVr, selection);
  TH1D* vr_all = static_cast<TH1D*>(vr_uls->Clone("vr_all"));
  vr_all->Add(vr_ls);

  PlotStyle::Options opt_vr = opt;
  opt_vr.xlabel = "v_{r} [cm]";
  opt_vr.ylabel = "Events / 0.1 cm";
  opt_vr.logY = true;
  opt_vr.headroom = 1.9; // room for the selection lines
  TCanvas* c_vr = PlotStyle::Draw({
    {vr_all, "All"},
    {vr_uls, "ULS"},
    {vr_ls, "LS"}
  }, opt_vr);
  if (!c_vr) return;
  DrawLines(WithMassWindow(), opt.annotationX, BelowNote(opt));
  c_vr->Print(outDir + "vz_pion_vr.png");
  c_vr->Print(outDir + "vz_pion_vr.pdf");

  // ---------------------------------------------------------------------------------
  // vz before and after vr < 3 cm, All / ULS / LS on one canvas each.
  // ---------------------------------------------------------------------------------
  const TString vr_cut[2] = {"", "&&" + kVr + "<3"};
  const TString vz_note[2] = {"ZDCMB",
                              "ZDCMB, v_{r} < 3 cm"};
  const TString vz_name[2] = {"vz_pion_vz", "vz_pion_vz_vr3"};
  for (int i = 0; i < 2; ++i) {
    TH1D* vz_uls = new TH1D(vz_name[i] + "_uls", "", 100, -250, 250);
    TH1D* vz_ls = new TH1D(vz_name[i] + "_ls", "", 100, -250, 250);
    Project(uls_tree, "uls", vz_uls, "P_phi_vz", selection + vr_cut[i]);
    Project(ls_tree, "ls", vz_ls, "P_phi_vz", selection + vr_cut[i]);
    TH1D* vz_all = static_cast<TH1D*>(vz_uls->Clone(vz_name[i] + "_all"));
    vz_all->Add(vz_ls);

    PlotStyle::Options opt_vz = opt;
    opt_vz.xlabel = "v_{z} [cm]";
    opt_vz.ylabel = "Events / 5 cm";
    opt_vz.note = vz_note[i];
    TCanvas* c_vz = PlotStyle::Draw({
      {vz_all, "All"},
      {vz_uls, "ULS"},
      {vz_ls, "LS"}
    }, opt_vz);
    if (!c_vz) return;
    DrawLines(WithMassWindow(), opt.annotationX, BelowNote(opt));
    c_vz->Print(outDir + vz_name[i] + ".png");
    c_vz->Print(outDir + vz_name[i] + ".pdf");
  }

  // ---------------------------------------------------------------------------------
  // vx and vy after vr < 3 cm, All / ULS / LS (PDF only), with a double-Gaussian fit (common
  // mean, binned likelihood) to All. The width reflects the two-track vertex resolution.
  // ---------------------------------------------------------------------------------
  for (TString axis : {"x", "y"}) {
    const TString name = "v" + axis + "_pion_vr3";
    TH1D* v_uls = new TH1D(name + "_uls", "", 240, -3, 3);
    TH1D* v_ls = new TH1D(name + "_ls", "", 240, -3, 3);
    Project(uls_tree, "uls", v_uls, "P_phi_v" + axis, selection + vr_cut[1]);
    Project(ls_tree, "ls", v_ls, "P_phi_v" + axis, selection + vr_cut[1]);
    TH1D* v_all = static_cast<TH1D*>(v_uls->Clone(name + "_all"));
    v_all->Add(v_ls);

    const char* model = "[0]*exp(-0.5*((x-[1])/[2])^2)+[3]*exp(-0.5*((x-[1])/[4])^2)";
    TF1* fit = new TF1(name + "_fit", model, -3, 3);
    const double peak = v_all->GetMaximum();
    fit->SetParameters(0.8 * peak, v_all->GetBinCenter(v_all->GetMaximumBin()), 0.3, 0.2 * peak, 1.0);
    fit->SetParLimits(0, 0, 10 * peak);
    fit->SetParLimits(2, 0.02, 0.6);  // narrow
    fit->SetParLimits(3, 0, 10 * peak);
    fit->SetParLimits(4, 0.6, 3.0);   // wide
    v_all->Fit(fit, "QRLN0");
    const double s1 = fit->GetParameter(2), s2 = fit->GetParameter(4);
    const double w2 = fit->GetParameter(3) * s2 / (fit->GetParameter(0) * s1 + fit->GetParameter(3) * s2);
    const double chi2 = v_all->Chisquare(fit, "R");
    int ndf = -fit->GetNumberFreeParameters();
    for (int bin = 1; bin <= v_all->GetNbinsX(); ++bin) ndf += v_all->GetBinContent(bin) > 0;
    const TString line = TString::Format(
           "v%s: mean=%.4f+-%.4f sigma1=%.4f+-%.4f sigma2=%.3f+-%.3f w2=%.3f chi2/ndf=%.0f/%d\n", axis.Data(),
           fit->GetParameter(1), fit->GetParError(1), s1, fit->GetParError(2), s2, fit->GetParError(4), w2,
           chi2, ndf);
    printf("%s", line.Data());
    fprintf(summaryFile, "%s", line.Data());

    PlotStyle::Options opt_v = opt;
    opt_v.xlabel = "v_{" + axis + "} [cm]";
    opt_v.ylabel = "Events / 0.025 cm";
    opt_v.note = vz_note[1];
    opt_v.legendX1 = 0.49;   // compact legend, fit summary beside it
    opt_v.legendX2 = 0.69;
    opt_v.legendTextSize = 0.027;
    opt_v.showEntries = false; // keeps the legend clear of the fit summary
    double ymax = 0;
    for (int bin = 1; bin <= v_all->GetNbinsX(); ++bin) ymax = std::max(ymax, v_all->GetBinContent(bin));
    opt_v.YRange(0, ymax / 0.62);
    TCanvas* c_v = PlotStyle::Draw({
      {v_all, "All"},
      {v_uls, "ULS"},
      {v_ls, "LS"}
    }, opt_v);
    if (!c_v) return;
    c_v->cd();
    TF1* narrow = new TF1(name + "_narrow", "gaus", -3, 3);
    narrow->SetParameters(fit->GetParameter(0), fit->GetParameter(1), s1);
    TF1* wide = new TF1(name + "_wide", "gaus", -3, 3);
    wide->SetParameters(fit->GetParameter(3), fit->GetParameter(1), s2);
    const int colors[3] = {kBlack, PlotStyle::Color(4), PlotStyle::Color(3)};
    TF1* curves[3] = {fit, narrow, wide};
    for (int i = 0; i < 3; ++i) {
      curves[i]->SetNpx(1000);
      curves[i]->SetLineColor(colors[i]);
      curves[i]->SetLineWidth(i == 0 ? 3 : 2);
      curves[i]->SetLineStyle(i == 0 ? 1 : 2);
      curves[i]->Draw("SAME");
    }
    TLegend* legend = nullptr;
    for (TObject* obj : *c_v->GetListOfPrimitives())
      if ((legend = dynamic_cast<TLegend*>(obj))) break;
    if (legend) {
      legend->SetY1NDC(opt_v.legendY2 - 0.04 * 6);
      legend->AddEntry(fit, "Double Gaussian (All)", "l");
      legend->AddEntry(narrow, "Narrow", "l");
      legend->AddEntry(wide, "Wide", "l");
    }
    DrawLines({TString::Format("#mu = %.3f #pm %.3f cm", fit->GetParameter(1), fit->GetParError(1)),
               TString::Format("#sigma_{1} = %.3f #pm %.3f cm", s1, fit->GetParError(2)),
               TString::Format("#sigma_{2} = %.2f #pm %.2f cm", s2, fit->GetParError(4)),
               TString::Format("w_{2} = %.2f, #chi^{2}/ndf = %.0f/%d", w2, chi2, ndf)},
              opt_v.legendX2 + 0.01, opt_v.legendY2 - 0.005, 0.027);
    DrawLines(WithMassWindow(), opt.annotationX, BelowNote(opt));
    c_v->Print(outDir + name + ".pdf");
  }

  // ---------------------------------------------------------------------------------
  // Double-Gaussian vz fits: ULS only and ULS - LS, with and without vr < 3 cm.
  // vzFit[i][0] = ULS, vzFit[i][1] = ULS - LS;  i = 0 no Vr cut, i = 1 Vr < 3 cm.
  // ---------------------------------------------------------------------------------
  const TString fit_note[2] = {"ZDCMB, no v_{r} cut",
                               "ZDCMB, v_{r} < 3 cm"};
  const TString fit_name[2] = {"vz_pion_fit", "vz_pion_fit_vr3"};
  VzFitResult vzFit[2][2];
  TH1D* fitHist[2][2]; // the fitted histograms, same indices
  for (int i = 0; i < 2; ++i) {
    TH1D* fit_uls = new TH1D(fit_name[i] + "_uls_h", "", 80, -200, 200);
    TH1D* fit_ls = new TH1D(fit_name[i] + "_ls_h", "", 80, -200, 200);
    Project(uls_tree, "uls", fit_uls, "P_phi_vz", selection + vr_cut[i]);
    Project(ls_tree, "ls", fit_ls, "P_phi_vz", selection + vr_cut[i]);

    PlotStyle::Options opt_fit = opt;
    opt_fit.note = fit_note[i];
    FitVzPair(fit_uls, fit_ls, opt_fit, fit_name[i], WithMassWindow(), vzFit[i][0], vzFit[i][1]);
    fitHist[i][0] = fit_uls;
    fitHist[i][1] = static_cast<TH1D*>(gDirectory->FindObject(fit_name[i] + "_sub_h")); // made by FitVzPair
  }

  // ---------------------------------------------------------------------------------
  // The vertex efficiency.
  //   nominal: f_both of ULS - LS without a Vr cut;
  //   uncertainty: the largest difference to it among f_both and f_count of the four fits.
  // ---------------------------------------------------------------------------------
  const VzFitResult lum = vzFit[0][1];
  const double eps_vz = lum.f_both;
  double eps_vz_err = 0;
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      eps_vz_err = std::max(eps_vz_err, std::abs(vzFit[i][j].f_both - eps_vz));
      eps_vz_err = std::max(eps_vz_err, std::abs(vzFit[i][j].f_count - eps_vz));
    }
  }

  // Summary of the four fits and of the result.
  const TString fit_label[2][2] = {{"vz_pion_fit_uls", "vz_pion_fit_sub"}, {"vz_pion_fit_vr3_uls", "vz_pion_fit_vr3_sub"}};
  fprintf(summaryFile, "\n# double-Gaussian vz fits; fractions inside %g <= vz <= %g cm\n", kVzLow, kVzHigh);
  fprintf(summaryFile, "# %-22s %9s %9s %9s %9s %8s %10s %9s %9s %9s\n", "fit", "mu1", "sigma1", "mu2", "sigma2", "w2",
          "chi2/ndf", "f_narrow", "f_both", "f_count");
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      const VzFitResult& r = vzFit[i][j];
      fprintf(summaryFile, "%-24s %9.4f %9.4f %9.4f %9.4f %8.5f %7.1f/%-2d %9.6f %9.6f %9.6f\n", fit_label[i][j].Data(),
              r.mu1, r.sigma1, r.mu2, r.sigma2, r.w2, r.chi2, r.ndf, r.f_narrow, r.f_both, r.f_count);
    }
  }
  fprintf(summaryFile, "\n# in-time luminous region (vz_pion_fit_sub: ULS - LS, no Vr cut)\n");
  fprintf(summaryFile, "lum_mu1    = %.6f cm\nlum_sigma1 = %.6f cm\nlum_mu2    = %.6f cm\nlum_sigma2 = %.6f cm\nlum_w2     = %.6f\n",
          lum.mu1, lum.sigma1, lum.mu2, lum.sigma2, lum.w2);
  fprintf(summaryFile, "eps_vz     = %.6f +- %.6f   (f_both; +- = largest difference among f_both, f_count of the four fits)\n",
          eps_vz, eps_vz_err);
  printf("luminous region: mu1 = %.6f, sigma1 = %.6f, mu2 = %.6f, sigma2 = %.6f, w2 = %.6f\n", lum.mu1, lum.sigma1, lum.mu2,
         lum.sigma2, lum.w2);
  printf("eps_vz = %.6f +- %.6f  (%g <= vz <= %g cm)\n", eps_vz, eps_vz_err, kVzLow, kVzHigh);
  fclose(summaryFile);

  // ---------------------------------------------------------------------------------
  // vx:vy panels
  // ---------------------------------------------------------------------------------
  PlotStyle::Options opt2 = opt;
  opt2.xlabel = "v_{x} [cm]";
  opt2.ylabel = "v_{y} [cm]";
  opt2.logY = true;
  opt2.showEntries = false; // entries are listed with the selection, top right

  // vx:vy panels (ULS + LS unless noted); x spans are 1.2x the y spans so circles stay round.
  struct Panel { TString name, cut, note; int nx, ny; double x, ylo, yhi; bool uls_only; };
  const Panel panels[4] = {
    {"vz_pion_vxvy", "", "ZDCMB", 360, 300, 18, -11, 19, false},
    {"vz_pion_vxvy_ring", "&&" + kVr + ">2&&" + kVr + "<6", "ZDCMB, 2 < v_{r} < 6 cm",
     228, 190, 11.4, -6, 13, false},
    {"vz_pion_vxvy_vr3", "&&" + kVr + "<3", "ZDCMB, v_{r} < 3 cm",
     234, 195, 7.8, -4, 9, false},
    {"vz_pion_vxvy_vr3_uls", "&&" + kVr + "<3", "ZDCMB, v_{r} < 3 cm, ULS",
     234, 195, 7.8, -4, 9, true}};
  for (const Panel& panel : panels) {
    TH2D* xy = new TH2D(panel.name + "_h", "", panel.nx, -panel.x, panel.x,
                        panel.ny, panel.ylo, panel.yhi);
    Project(uls_tree, "uls", xy, "P_phi_vy:P_phi_vx", selection + panel.cut);
    if (!panel.uls_only) {
      TH2D* xy_ls = static_cast<TH2D*>(xy->Clone(panel.name + "_ls_h"));
      xy_ls->Reset();
      Project(ls_tree, "ls", xy_ls, "P_phi_vy:P_phi_vx", selection + panel.cut);
      xy->Add(xy_ls);
    }
    opt2.note = panel.note;
    Draw2D(xy, opt2);
    std::vector<TString> lines = WithMassWindow();
    lines.push_back(("Entries = " + PlotStyle::ShortNumber(xy->GetEntries())).c_str());
    DrawLines(lines, kDraw2DRight, opt2.annotationY, 0.028, 33);
    gPad->Print(outDir + panel.name + ".png");
    gPad->Print(outDir + panel.name + ".pdf");
  }

  // ---------------------------------------------------------------------------------
  // Save: the luminous region, the efficiency, and the two histograms of the nominal fit
  // ---------------------------------------------------------------------------------
  TFile* out = new TFile(outDir + "vz_efficiency.root", "RECREATE");
  TParameter<double>("lum_mu1", lum.mu1).Write();
  TParameter<double>("lum_sigma1", lum.sigma1).Write();
  TParameter<double>("lum_mu2", lum.mu2).Write();
  TParameter<double>("lum_sigma2", lum.sigma2).Write();
  TParameter<double>("lum_w2", lum.w2).Write();
  TParameter<double>("eps_vz", eps_vz).Write();
  TParameter<double>("eps_vz_err", eps_vz_err).Write();
  fitHist[0][0]->Write();
  fitHist[0][1]->Write();
  out->Close();
}
