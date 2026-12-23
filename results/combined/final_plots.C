// Run from results/combined/, after joint_fit.C and all three systematics.C runs:   root -l -b -q final_plots.C
//
// FINAL RESULT PLOTS: the three pT ranges with their statistical errors
// (bars) and systematic uncertainties (boxes), and the combined fit of joint_fit.C with its 68% band
// (statistical, with the uncertainty of c and s; how it is made: header of joint_fit.C).
// Each pT, pT^2 and y point uses the assigned errors for its bin.
// Integrated results use shifts of the complete integral. The fit uses whole varied
// spectra. Its band is independent of how the systematic boxes are drawn.
// One scale uncertainty applies to all samples and is reported outside the boxes.
//
// Reads   ../<sample>/output/systematics/systematics.root (all three regions)
//             dsigma_dpt, dsigma_dpt2, dsigma_dy (outer samples only) (TH1D, statistical) and <name>_syst (TGraphAsymmErrors, systematic)
//         output/joint_fit.root     the fit parameters with their errors, and the bands of the fit
//                                   (band_total_exponential, band_coherent_exponential, band_incoherent_exponential)
// Writes, in output/
//   final_dpt2_log.pdf/.png      dsigma/dpT^2 of all three samples on log scales, with the combined fit
//   final_dpt2_linear.pdf/.png   the same on linear scales, one pad per sample
//   final_dpt.pdf/.png           dsigma/dpT, one pad per sample
//   final_dy.pdf/.png            dsigma/dy, one pad per sample
//   final_dpt2_log_theory.pdf/.png, final_dpt2_linear_theory.pdf/.png
//                                the same two dsigma/dpT^2 plots with the bSat (IPsat) curves of theory/
//   final_results.txt            the integrated cross sections and every bin, with both uncertainties
//
// Theory curves (theory/, copies of the files of the theorist): dsigma/dt of the bSat model in ub/(GeV/c)^2,
//   dsigmadt_bSat_333_14.3_coh.root    hdsigmadt_coherent     coherent, with the photon flux
//   dsigmadt_bSat_333_14.3_incoh.root  hdsigmadt_incoherent   incoherent, WITHOUT the photon flux
// The incoherent curve is multiplied by 5.83, the photon flux n(k+) + n(k-) for mutual neutron emission
// averaged over |y| < 0.5. The curves are drawn as lines through the bin centres of the histograms.
#include "joint_fit.C" // only for its include files
#include "../CrossSectionScale.h"
#include "TGraphErrors.h"
#include "TGraph.h"

void final_plots()
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    TString outDir = "output/";
    const char *folder[] = {"coherent", "intermediate", "incoherent"};
    const char *sampleTitle[] = {"Coherent", "Intermediate", "Incoherent"};
    const char *observable[3] = {"dpt", "dpt2", "dy"};
    int color[] = {kBlue + 1, kTeal + 3, kRed + 1};
    const int nObs[]={3,2,3};
    const int nBins[]={4,2,7};

    // ---------------------------------------------------------------------------------
    // Results of the three chains: [sample][observable]
    // ---------------------------------------------------------------------------------
    TH1D *hist[3][3];
    TGraphAsymmErrors *syst[3][3];
    TGraphAsymmErrors *stat[3][3]; // the same points as hist, as a graph (for log x axes)
    double sigma[3], sigmaStat[3], systUp[3], systDown[3];
    for (int s = 0; s < 3; s++)
    {
        TFile *file = TFile::Open(Form("../%s/output/systematics/systematics.root", folder[s]));
        if(!file || file->IsZombie()) throw std::runtime_error("Cannot open sample systematics");
        for (int o = 0; o < nObs[s]; o++)
        {
            hist[s][o] = (TH1D *)file->Get(Form("dsigma_%s", observable[o]));
            if(!hist[s][o] || (o!=2 && hist[s][o]->GetNbinsX()!=nBins[s]) ||
               !file->Get<TGraphAsymmErrors>(Form("dsigma_%s_syst", observable[o])))
                throw std::runtime_error(Form("Missing or mismatched %s spectrum for %s",observable[o],folder[s]));
            hist[s][o]->SetDirectory(0);
            syst[s][o] = (TGraphAsymmErrors *)file->Get(Form("dsigma_%s_syst", observable[o]))->Clone(Form("syst_%d_%d", s, o));
            stat[s][o] = new TGraphAsymmErrors();
            for (int b = 1; b <= hist[s][o]->GetNbinsX(); b++)
            {
                stat[s][o]->SetPoint(b - 1, hist[s][o]->GetBinCenter(b), hist[s][o]->GetBinContent(b));
                stat[s][o]->SetPointError(b - 1, 0, 0, hist[s][o]->GetBinError(b), hist[s][o]->GetBinError(b));
            }
            stat[s][o]->SetMarkerStyle(s==1 ? 33 : (s==2 ? 21 : 20));
            stat[s][o]->SetMarkerSize(s==1 ? 2.0 : 1.1);
            stat[s][o]->SetMarkerColor(color[s]);
            stat[s][o]->SetLineColor(color[s]);
            stat[s][o]->SetLineWidth(2);
            syst[s][o]->SetFillColorAlpha(color[s], 0.30);
            syst[s][o]->SetLineColor(color[s]);
        }
        sigma[s] = ((TParameter<double> *)file->Get("sigma"))->GetVal();
        sigmaStat[s] = ((TParameter<double> *)file->Get("sigma_stat"))->GetVal();
        systUp[s] = ((TParameter<double> *)file->Get("syst_up"))->GetVal();
        systDown[s] = ((TParameter<double> *)file->Get("syst_down"))->GetVal();
        file->Close();
    }
    gROOT->cd();

    // the combined fit, exponential incoherent shape: parameters and the 68% bands (central curve + band)
    TFile *fitFile = TFile::Open("output/joint_fit.root");
    if(!fitFile || fitFile->IsZombie()) throw std::runtime_error("Missing joint fit");
    auto data=fitFile->Get<TH1D>("data");
    if(!data || data->GetNbinsX()!=13) throw std::runtime_error("Expected a 13-point joint fit");
    int index=0;
    for(int s=0;s<3;s++)for(int j=1;j<=nBins[s];j++){
        index++;
        auto h=hist[s][1];
        if(std::abs(data->GetBinCenter(index)-h->GetBinCenter(j))>1e-12 ||
           data->GetBinContent(index)!=h->GetBinContent(j) || data->GetBinError(index)!=h->GetBinError(j))
            throw std::runtime_error("Cross sections and joint fit differ");
    }
    double radius = ((TParameter<double> *)fitFile->Get("R_exponential"))->GetVal();
    double radiusErr = ((TParameter<double> *)fitFile->Get("R_exponential_err"))->GetVal();
    double radiusSys = ((TParameter<double> *)fitFile->Get("R_sys"))->GetVal();
    double radiusCs = ((TParameter<double> *)fitFile->Get("R_from_cs"))->GetVal();
    double slope = ((TParameter<double> *)fitFile->Get("slope_exponential"))->GetVal();
    double slopeErr = ((TParameter<double> *)fitFile->Get("slope_exponential_err"))->GetVal();
    double slopeSys = ((TParameter<double> *)fitFile->Get("slope_sys"))->GetVal();
    double slopeCs=fitFile->Get<TParameter<double>>("slope_from_cs")->GetVal();
    double chi2=fitFile->Get<TParameter<double>>("chi2_exponential")->GetVal();
    int ndf=fitFile->Get<TParameter<int>>("ndf_exponential")->GetVal();
    TGraphAsymmErrors *total = (TGraphAsymmErrors *)fitFile->Get("band_total_exponential")->Clone("total");
    TGraphAsymmErrors *coherent = (TGraphAsymmErrors *)fitFile->Get("band_coherent_exponential")->Clone("coherent");
    TGraphAsymmErrors *incoherent = (TGraphAsymmErrors *)fitFile->Get("band_incoherent_exponential")->Clone("incoherent");
    fitFile->Close();
    gROOT->cd();
    total->SetLineColor(kBlack);
    total->SetLineWidth(2);
    total->SetFillColorAlpha(kGray + 2, 0.35);
    coherent->SetLineColor(kBlue + 1);
    coherent->SetLineStyle(2);
    coherent->SetFillColorAlpha(kBlue + 1, 0.15);
    incoherent->SetLineColor(kRed + 1);
    incoherent->SetLineStyle(2);
    incoherent->SetFillColorAlpha(kRed + 1, 0.15);

    // Export each native histogram and its corresponding statistical and systematic errors.
    TFile output(outDir+"final_results.root","RECREATE");
    CrossSectionScale::writeParameters();
    for(int s=0;s<3;s++){
        auto directory=output.mkdir(folder[s]);directory->cd();
        TParameter<double>("sigma",sigma[s]).Write();
        TParameter<double>("sigma_stat",sigmaStat[s]).Write();
        TParameter<double>("syst_up",systUp[s]).Write();
        TParameter<double>("syst_down",systDown[s]).Write();
        for(int o=0;o<nObs[s];o++){
            hist[s][o]->Write(Form("dsigma_%s",observable[o]));
            syst[s][o]->Write(Form("dsigma_%s_syst",observable[o]));
        }
    }
    output.cd();
    // Cosmetic box widths for the logarithmic plots only.
    TGraphAsymmErrors *systLog[3];
    for (int s = 0; s < 3; s++)
    {
        systLog[s] = (TGraphAsymmErrors *)syst[s][1]->Clone(Form("syst_log_%d", s));
        for (int i = 0; i < systLog[s]->GetN(); i++)
        {
            double x = systLog[s]->GetPointX(i);
            systLog[s]->SetPointEXlow(i, 0.10 * x);
            systLog[s]->SetPointEXhigh(i, 0.11 * x);
        }
    }

    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.036);

    // ---------------------------------------------------------------------------------
    // dsigma/dpT^2, log scales, three samples and the fit
    // ---------------------------------------------------------------------------------
    TCanvas *cLog = new TCanvas("cLog", "", 900, 750);
    cLog->SetLeftMargin(0.14);
    cLog->SetRightMargin(0.04);
    cLog->SetTopMargin(0.05);
    cLog->SetBottomMargin(0.13);
    cLog->SetTicks(1, 1);
    cLog->SetLogx();
    cLog->SetLogy();
    TH1F *frameLog = cLog->DrawFrame(2e-4, 0.003, 1.0, 1e5, ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]");
    frameLog->GetYaxis()->SetTitleOffset(1.35);
    coherent->Draw("3 SAME"); // the bands
    incoherent->Draw("3 SAME");
    total->Draw("3 SAME");
    coherent->Draw("LX SAME"); // the central curves
    incoherent->Draw("LX SAME");
    total->Draw("LX SAME");
    for (int s = 0; s < 3; s++)
    {
        systLog[s]->Draw("E2 SAME");
        stat[s][1]->Draw("P SAME");
    }
    text.SetTextSize(0.032);
    text.DrawLatex(0.33, 0.90, "#phi #rightarrow K^{+}K^{-}, Au+Au #sqrt{s_{NN}} = 200 GeV, |y| < 0.5");
    text.DrawLatex(0.33, 0.855, "mutual neutron emission (zdcmb)");
    text.DrawLatex(0.33, 0.81, Form("13-point fit: R_{WS} = %.2f #pm %.2f (stat) #pm %.2f (syst) fm", radius, radiusErr, radiusSys));
    text.DrawLatex(0.33, 0.765, Form("b = %.2f #pm %.2f (stat) #pm %.2f (syst) (GeV/c)^{-2}", slope, slopeErr, slopeSys));
    text.SetTextSize(0.036);
    TLegend *legLog = new TLegend(0.17, 0.143, 0.568, 0.385);
    legLog->SetBorderSize(0);
    legLog->SetFillStyle(0);
    legLog->SetTextSize(0.028);
    legLog->AddEntry(stat[0][1], "coherent bins, stat.", "pe");
    legLog->AddEntry(stat[1][1], "intermediate bins, stat.", "pe");
    legLog->AddEntry(stat[2][1], "incoherent bins, stat.", "pe");
    legLog->AddEntry(systLog[0], "systematic", "f");
    legLog->AddEntry(total, "combined fit, 68% band", "lf");
    legLog->AddEntry(coherent, "its coherent part", "lf");
    legLog->AddEntry(incoherent, "its incoherent part", "lf");
    legLog->Draw();
    cLog->Write("final_dpt2_log");
    cLog->Print(outDir + "final_dpt2_log.pdf");
    cLog->Print(outDir + "final_dpt2_log.png");

    // ---------------------------------------------------------------------------------
    // The three observables on linear scales, one pad per sample
    // ---------------------------------------------------------------------------------
    const char *axisTitle[3] = {";pair p_{T} [GeV/c];d#sigma/dp_{T} [mb/(GeV/c)]", ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]", ";pair y;d#sigma/dy [mb]"};
    const char *fileName[3] = {"final_dpt", "final_dpt2_linear", "final_dy"};
    for (int o = 0; o < 3; o++)
    {
        TCanvas *canvas = new TCanvas(Form("cLinear%d", o), "", o==2?1500:2040, o==2?650:610);
        canvas->Divide(o==2?2:3, 1);
        for (int s = 0; s < 3; s++)
        {
            if(o>=nObs[s]) continue;
            canvas->cd(o==2 && s==2 ? 2 : s+1);
            gPad->SetLeftMargin(0.14);
            gPad->SetRightMargin(0.04);
            gPad->SetTopMargin(0.06);
            gPad->SetBottomMargin(0.13);
            gPad->SetTicks(1, 1);
            double top = 0;
            for (int b = 1; b <= hist[s][o]->GetNbinsX(); b++)
                top = std::max(top, hist[s][o]->GetBinContent(b) + std::max(hist[s][o]->GetBinError(b), syst[s][o]->GetErrorYhigh(b - 1)));
            double xLow = hist[s][o]->GetXaxis()->GetXmin(), xHigh = hist[s][o]->GetXaxis()->GetXmax();
            double margin = 0.03 * (xHigh - xLow);
            TH1F *frame = gPad->DrawFrame(o == 2 ? xLow : std::max(0.0, xLow - margin), 0, xHigh + (o == 2 ? 0 : margin), 1.5 * top, axisTitle[o]);
            frame->GetYaxis()->SetTitleOffset(1.4);
            if (o == 1 && s == 0) frame->GetXaxis()->SetNdivisions(505);
            TLegend *legend = new TLegend(0.48, 0.70, 0.93, 0.90);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextSize(0.036);
            if (o == 1) // the combined fit on the pT^2 spectrum
            {
                total->Draw("3 SAME");
                total->Draw("LX SAME");
                legend->AddEntry(total, "combined fit, 68% band", "lf");
            }
            syst[s][o]->Draw("E2 SAME");
            stat[s][o]->Draw("P SAME");
            legend->AddEntry(stat[s][o], "data, statistical", "pe");
            legend->AddEntry(syst[s][o], "systematic", "f");
            legend->Draw();
            text.DrawLatex(0.14, 0.95, Form("%s #phi #rightarrow K^{+}K^{-}, |y| < 0.5", sampleTitle[s]));
        }
        canvas->Write(fileName[o]);
        canvas->Print(outDir + fileName[o] + ".pdf");
        canvas->Print(outDir + fileName[o] + ".png");
    }

    // ---------------------------------------------------------------------------------
    // The same dsigma/dpT^2 plots with the bSat curves
    // ---------------------------------------------------------------------------------
    const double incoherentFlux = 5.83; // photon flux factor of the incoherent curve, see the header
    TFile *theoryCoherentFile = TFile::Open("theory/dsigmadt_bSat_333_14.3_coh.root");
    TFile *theoryIncoherentFile = TFile::Open("theory/dsigmadt_bSat_333_14.3_incoh.root");
    TH1D *theoryHist[2] = {(TH1D *)theoryCoherentFile->Get("hdsigmadt_coherent"), (TH1D *)theoryIncoherentFile->Get("hdsigmadt_incoherent")};
    double theoryScale[2] = {1.0 / 1000, incoherentFlux / 1000}; // ub -> mb, and the flux of the incoherent curve
    gROOT->cd();
    TGraph *theory[2];
    for (int s = 0; s < 2; s++)
    {
        theory[s] = new TGraph();
        for (int b = 1; b <= theoryHist[s]->GetNbinsX(); b++) theory[s]->SetPoint(b - 1, theoryHist[s]->GetBinCenter(b), theoryScale[s] * theoryHist[s]->GetBinContent(b));
        theory[s]->SetLineColor(kViolet + 1);
        theory[s]->SetLineWidth(3);
        theory[s]->SetLineStyle(s == 0 ? 1 : 7);
    }
    const TString theoryLabel[]={"bSat coherent","bSat sum, bin averages",Form("bSat incoherent #times %.2f (flux)", incoherentFlux)};
    // Compare inclusive data to the sum, integrating each input histogram
    // on its own grid with the fractional width of every intersecting bin.
    TGraph sum;
    double pred[2][2]={};
    for(int j=0;j<2;j++){
        double lo=hist[1][1]->GetBinLowEdge(j+1),hi=hist[1][1]->GetBinLowEdge(j+2);
        for(int k=0;k<2;k++){
            auto h=theoryHist[k];double width=0;
            for(int m=1;m<=h->GetNbinsX();m++){
                double w=std::max(0.,std::min(hi,h->GetBinLowEdge(m+1))-std::max(lo,h->GetBinLowEdge(m)));
                pred[j][k]+=theoryScale[k]*w*h->GetBinContent(m)/(hi-lo);
                width+=w;
            }
            if(std::abs(width-(hi-lo))>1e-12)throw std::runtime_error("Incomplete bSat coverage");
        }
        sum.SetPoint(2*j,lo,pred[j][0]+pred[j][1]);sum.SetPoint(2*j+1,hi,pred[j][0]+pred[j][1]);
    }
    sum.SetLineColor(kBlack);sum.SetLineWidth(3);
    TGraph *comparison[]={theory[0],&sum,theory[1]};
    output.cd();
    for(int s=0;s<3;s++)comparison[s]->Write(Form("bsat_%s",folder[s]));

    // log scales, three samples
    TCanvas *cLogTheory = new TCanvas("cLogTheory", "", 900, 750);
    cLogTheory->SetLeftMargin(0.14);
    cLogTheory->SetRightMargin(0.04);
    cLogTheory->SetTopMargin(0.05);
    cLogTheory->SetBottomMargin(0.13);
    cLogTheory->SetTicks(1, 1);
    cLogTheory->SetLogx();
    cLogTheory->SetLogy();
    TH1F *frameLogTheory = cLogTheory->DrawFrame(2e-4, 0.003, 1.0, 1e5, ";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]");
    frameLogTheory->GetYaxis()->SetTitleOffset(1.35);
    theory[0]->Draw("L SAME");
    theory[1]->Draw("L SAME");
    sum.Draw("L SAME");
    for (int s = 0; s < 3; s++)
    {
        systLog[s]->Draw("E2 SAME");
        stat[s][1]->Draw("P SAME");
    }
    text.SetTextSize(0.032);
    text.DrawLatex(0.40, 0.90, "#phi #rightarrow K^{+}K^{-}, Au+Au #sqrt{s_{NN}} = 200 GeV, |y| < 0.5");
    text.DrawLatex(0.40, 0.855, "mutual neutron emission (zdcmb)");
    text.SetTextSize(0.036);
    TLegend *legLogTheory = new TLegend(0.17, 0.143, 0.58, 0.398);
    legLogTheory->SetBorderSize(0);
    legLogTheory->SetFillStyle(0);
    legLogTheory->SetTextSize(0.030);
    legLogTheory->AddEntry(stat[0][1], "coherent bins, stat.", "pe");
    legLogTheory->AddEntry(stat[1][1], "intermediate bins, stat.", "pe");
    legLogTheory->AddEntry(stat[2][1], "incoherent bins, stat.", "pe");
    legLogTheory->AddEntry(systLog[0], "systematic", "f");
    legLogTheory->AddEntry(theory[0], theoryLabel[0], "l");
    legLogTheory->AddEntry(theory[1], theoryLabel[2], "l");
    legLogTheory->AddEntry(&sum, theoryLabel[1], "l");
    legLogTheory->Draw();
    cLogTheory->Write("final_dpt2_log_theory");
    cLogTheory->Print(outDir + "final_dpt2_log_theory.pdf");
    cLogTheory->Print(outDir + "final_dpt2_log_theory.png");

    // linear scales, one pad per sample
    TCanvas *cLinearTheory = new TCanvas("cLinearTheory", "", 2040, 610);
    cLinearTheory->Divide(3, 1);
    for (int s = 0; s < 3; s++)
    {
        cLinearTheory->cd(s + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.06);
        gPad->SetBottomMargin(0.13);
        gPad->SetTicks(1, 1);
        double top = 0;
        for (int b = 1; b <= hist[s][1]->GetNbinsX(); b++) top = std::max(top, hist[s][1]->GetBinContent(b) + std::max(hist[s][1]->GetBinError(b), syst[s][1]->GetErrorYhigh(b - 1)));
        double xLow = hist[s][1]->GetXaxis()->GetXmin(), xHigh = hist[s][1]->GetXaxis()->GetXmax();
        double margin = 0.03 * (xHigh - xLow);
        TH1F *frame = gPad->DrawFrame(std::max(0.0, xLow - margin), 0, xHigh + margin, 1.5 * top, axisTitle[1]);
        frame->GetYaxis()->SetTitleOffset(1.4);
        if (s == 0) frame->GetXaxis()->SetNdivisions(505);
        comparison[s]->Draw("L SAME");
        syst[s][1]->Draw("E2 SAME");
        stat[s][1]->Draw("P SAME");
        TLegend *legend = new TLegend(0.42, 0.70, 0.93, 0.90);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(0.036);
        legend->AddEntry(stat[s][1], "data, statistical", "pe");
        legend->AddEntry(syst[s][1], "systematic", "f");
        legend->AddEntry(comparison[s], theoryLabel[s], "l");
        legend->Draw();
        text.DrawLatex(0.14, 0.95, Form("%s #phi #rightarrow K^{+}K^{-}, |y| < 0.5", sampleTitle[s]));
    }
    cLinearTheory->Write("final_dpt2_linear_theory");
    cLinearTheory->Print(outDir + "final_dpt2_linear_theory.pdf");
    cLinearTheory->Print(outDir + "final_dpt2_linear_theory.png");

    // ---------------------------------------------------------------------------------
    // Numbers
    // ---------------------------------------------------------------------------------
    FILE *out = fopen(outDir + "final_results.txt", "w");
    fprintf(out, "# phi -> K+K-, Au+Au 200 GeV, zdcmb (mutual neutron emission), |y| < 0.5\n");
    fprintf(out, "# value +- statistical +systematic -systematic.\n# ");
    CrossSectionScale::print(out);
    fprintf(out, "# Per-bin systematics for pT and rapidity. The pT^2 bins use the corresponding pT fractions.\n\n");
    const char *range[] = {"pT <= 0.1 GeV/c", "0.1 < pT <= 0.3 GeV/c (inclusive)", "0.3 < pT < 0.9 GeV/c"};
    const char *unit[3] = {"dsigma/dpT [mb/(GeV/c)]", "dsigma/dpT^2 [mb/(GeV/c)^2]", "dsigma/dy [mb]"};
    for (int s = 0; s < 3; s++)
    {
        fprintf(out, "%s, %s:  sigma = %.4f +- %.4f +%.4f -%.4f mb   (stat %.1f%%, syst +%.1f -%.1f%%)\n", sampleTitle[s], range[s], sigma[s], sigmaStat[s], sigma[s] * systUp[s],
                sigma[s] * systDown[s], 100 * sigmaStat[s] / sigma[s], 100 * systUp[s], 100 * systDown[s]);
        for (int o = 0; o < nObs[s]; o++)
        {
            fprintf(out, "  %s\n", unit[o]);
            for (int b = 1; b <= hist[s][o]->GetNbinsX(); b++)
                fprintf(out, "    %9.6f to %9.6f   %10.4f +- %8.4f +%8.4f -%8.4f\n", hist[s][o]->GetXaxis()->GetBinLowEdge(b), hist[s][o]->GetXaxis()->GetBinUpEdge(b), hist[s][o]->GetBinContent(b),
                        hist[s][o]->GetBinError(b), syst[s][o]->GetErrorYhigh(b - 1), syst[s][o]->GetErrorYlow(b - 1));
        }
        fprintf(out, "\n");
    }
    fprintf(out, "bSat, intermediate bin averages [mb/(GeV/c)^2], incoherent flux %.2f\n",incoherentFlux);
    for(int i=0;i<2;i++)fprintf(out,"  %.4f to %.4f   coherent %.6f  incoherent %.6f  sum %.6f\n",hist[1][1]->GetBinLowEdge(i+1),hist[1][1]->GetBinLowEdge(i+2),pred[i][0],pred[i][1],pred[i][0]+pred[i][1]);
    fprintf(out, "13-point combined fit (exponential incoherent shape), chi2/ndf = %.4f/%d\n",chi2,ndf);
    fprintf(out, "  R = %.2f +- %.2f (stat) +- %.2f (syst) +- %.2f (c, s) fm   Woods-Saxon half-density radius\n", radius, radiusErr, radiusSys, radiusCs);
    fprintf(out, "  b = %.2f +- %.2f (stat) +- %.2f (syst) +- %.4f (c, s) (GeV/c)^-2\n", slope, slopeErr, slopeSys, slopeCs);
    fclose(out);
    printf("wrote %sfinal_*.pdf/.png and final_results.txt\n", outDir.Data());
}
