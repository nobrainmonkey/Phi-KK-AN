// Run from plots/mc/, after fill_mc_histograms.C for both samples:   root -l -b -q draw_validation.C
//
// VALIDATION OF THE EMBEDDING AGAINST THE DATA, for the coherent and the incoherent sample.
// The embedded pairs are the selected pairs of the MC efficiency step: all cuts of the data, the
// mass window, and the full weight (event weight, generated-pT weight, and for the incoherent
// sample the PID pass probability). The data are the unlike-sign pairs of the data skim inside the
// mass window, each with its pileup weight; they include the background under the peak
// (about 13% coherent, 12% incoherent) and the kaon PID cuts. In every comparison the embedding is
// scaled to the sum of the data.
//
// Mass: the generated mass of all generated pairs against that of the selected pairs (the selection
// prefers the upper side of the Breit-Wigner for coherent pairs), the generated against the
// reconstructed mass of the selected pairs, and their difference. The reconstructed shape is then
// used as a fixed template in the mass fit of the data, in place of the Voigtian: the fit of step 5
// of the chain is repeated here with both signal shapes and the nominal background q^a exp(-b q)
// (binned likelihood, function integrated over each bin; free: yield, mass shift, background).
//
// Reads   mc_histograms_<sample>.root                                     (fill_mc_histograms.C)
//         ../../results/<sample>/output/nominal/yield_2d/yield_2d.root          mass_all: the data mass spectrum
//         ../../results/<sample>/output/nominal/mc_efficiency/mc_efficiency.root  rc_mass: the template
// Writes, for <sample> = coherent, incoherent
//   mass_generated_<sample>.pdf       generated mass: all pairs and selected pairs
//   mass_reconstructed_<sample>.pdf   selected pairs: generated and reconstructed mass
//   mass_shift_<sample>.pdf           selected pairs: reconstructed minus generated mass
//   mass_template_fit_<sample>.pdf    data mass spectrum with the Voigtian fit and the template fit
//   kaon_nhits_fit_<sample>.pdf, kaon_nhits_dedx_<sample>.pdf, kaon_pt_<sample>.pdf, kaon_eta_<sample>.pdf
//   zdc_rate_<sample>.pdf, zdc_east_<sample>.pdf, zdc_west_<sample>.pdf    ZDC rates of the selected pairs
//   vz_selected_<sample>.pdf          reconstructed vertex z of the selected pairs
//   mass_smearing_scan_<sample>.pdf   change of -2 ln L of the template fit when the template is smeared with an extra Gaussian
//   validation_numbers.txt            chi2 of every comparison, means, the two mass fits, the smearing scan
#include "../NoteStyle.h"
#include "TFile.h"
#include "TGraph.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>

const double kaonMass = 0.493677;     // GeV/c^2
const double phiWidth = 0.004249;     // GeV/c^2, PDG
const double templateMass = 1.019461; // GeV/c^2, phi mass of the simulation
const double fitMassMin = 2 * kaonMass;
double binWidth = 0;         // width of a data mass bin, set before a fit
TH1D *signalTemplate = 0;    // reconstructed mass of the embedding, unit sum; 0: Voigtian
FILE *numbers = 0;           // validation_numbers.txt

// Fraction of the template between two masses (content spread evenly inside each template bin). As in step 5.
double templateFraction(double low, double high)
{
    TAxis *axis = signalTemplate->GetXaxis();
    if (low < axis->GetXmin()) low = axis->GetXmin();
    if (high > axis->GetXmax()) high = axis->GetXmax();
    if (high <= low) return 0;
    int binLow = axis->FindBin(low), binHigh = axis->FindBin(high);
    if (binHigh > axis->GetNbins()) binHigh = axis->GetNbins();
    if (binLow == binHigh) return signalTemplate->GetBinContent(binLow) * (high - low) / axis->GetBinWidth(binLow);
    double sum = signalTemplate->GetBinContent(binLow) * (axis->GetBinUpEdge(binLow) - low) / axis->GetBinWidth(binLow);
    for (int b = binLow + 1; b < binHigh; b++) sum += signalTemplate->GetBinContent(b);
    sum += signalTemplate->GetBinContent(binHigh) * (high - axis->GetBinLowEdge(binHigh)) / axis->GetBinWidth(binHigh);
    return sum;
}
// Signal in pairs per bin. par: 0 yield, 1 mass, 2 sigma, 3 Gamma (Voigtian); with the template only 0 and 1 are used.
double signalShape(double *x, double *par)
{
    if (signalTemplate)
    {
        double shift = par[1] - templateMass;
        int k = int((x[0] - fitMassMin) / binWidth);
        double low = fitMassMin + k * binWidth;
        return par[0] * templateFraction(low - shift, low + binWidth - shift);
    }
    return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}
// Background B0 q^a exp(-b q), q = M - 2 m_K. par: 0 B0, 1 a, 2 b
double backgroundShape(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
double totalShape(double *x, double *par) { return signalShape(x, par) + backgroundShape(x, par + 4); }

// One comparison of the embedding (line, scaled to the data) with the data (points). Returns chi2 and sets ndf.
double drawComparison(TH1D *mc, TH1D *data, const char *xTitle, const char *yTitle, const char *fileName, const char *sampleLine, const char *quantity, bool legendLeft = false)
{
    mc->Scale(data->Integral() / mc->Integral());
    double chi2 = 0;
    int ndf = -1; // the normalization is fixed to the data
    double top = 0;
    for (int b = 1; b <= data->GetNbinsX(); b++)
    {
        top = std::max(top, std::max(mc->GetBinContent(b), data->GetBinContent(b) + data->GetBinError(b)));
        if (data->GetBinError(b) <= 0) continue;
        double pull = (data->GetBinContent(b) - mc->GetBinContent(b)) / data->GetBinError(b);
        chi2 += pull * pull;
        ndf++;
    }
    TCanvas *c = noteCanvas(Form("c_%s", fileName));
    noteFrame(c, data->GetXaxis()->GetXmin(), 0, data->GetXaxis()->GetXmax(), 1.6 * top, xTitle, yTitle);
    noteHist(mc, 1, false);
    mc->SetLineStyle(1);
    noteHist(data, 0, true);
    mc->Draw("HIST SAME");
    data->Draw("E1 SAME");
    double x1 = legendLeft ? 0.18 : 0.60;
    TLegend *legend = noteLegend(x1, (legendLeft ? 0.70 : 0.925) - 0.051 * 2, x1 + 0.33, legendLeft ? 0.70 : 0.925);
    legend->AddEntry(data, "Data, mass window", "lep");
    legend->AddEntry(mc, "Embedding, weighted", "l");
    legend->Draw();
    noteLabel(sampleLine);
    c->Print(Form("%s.pdf", fileName));
    fprintf(numbers, "%-32s chi2/ndf = %6.1f / %2d   mean: data %.3f +- %.3f, embedding %.3f\n", fileName, chi2, ndf, data->GetMean(), data->GetMeanError(), mc->GetMean());
    return chi2;
}

void draw_validation()
{
    setNoteStyle();
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}", "Incoherent #phi #rightarrow K^{+}K^{-}"};
    numbers = fopen("validation_numbers.txt", "w");
    fprintf(numbers, "# Embedding against data, selected pairs in the mass window. Embedding scaled to the data; chi2 with the data errors only.\n");

    for (int s = 0; s < 2; s++)
    {
        TFile *file = TFile::Open(Form("mc_histograms_%s.root", sample[s]));
        fprintf(numbers, "\n=== %s ===\n", sample[s]);

        // -----------------------------------------------------------------------------
        // Mass shapes of the embedding (unit area)
        // -----------------------------------------------------------------------------
        TH1D *genAll = (TH1D *)file->Get("gen_mass_all");
        TH1D *genSelected = (TH1D *)file->Get("gen_mass_selected");
        TH1D *rcSelected = (TH1D *)file->Get("rc_mass_selected");
        TH1D *shift = (TH1D *)file->Get("mass_shift");
        genAll->Scale(1.0 / genAll->Integral());
        genSelected->Scale(1.0 / genSelected->Integral());
        rcSelected->Scale(1.0 / rcSelected->Integral());
        shift->Scale(1.0 / shift->Integral());
        fprintf(numbers, "generated mass: all pairs mean %.2f MeV, selected pairs mean %.2f MeV; reconstructed mean %.2f MeV\n", 1000 * genAll->GetMean(), 1000 * genSelected->GetMean(),
                1000 * rcSelected->GetMean());
        fprintf(numbers, "reconstructed - generated mass: mean %.2f MeV, RMS %.2f MeV\n", shift->GetMean(), shift->GetRMS());
        {
            TCanvas *c = noteCanvas(Form("c_mass_gen_%d", s));
            double top = 1.45 * std::max(genAll->GetMaximum(), genSelected->GetMaximum());
            noteFrame(c, 0.995, 0, 1.045, top, "Generated M_{KK} [GeV/c^{2}]", "Normalized");
            noteHist(genAll, 5, false);
            genAll->SetLineStyle(1);
            noteHist(genSelected, 0, false);
            genSelected->SetLineStyle(1);
            genAll->Draw("HIST SAME");
            genSelected->Draw("HIST SAME");
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(genAll, "All generated pairs", "l");
            legend->AddEntry(genSelected, "Selected pairs", "l");
            legend->Draw();
            noteLabel(sampleLine[s], "Embedding");
            c->Print(Form("mass_generated_%s.pdf", sample[s]));
        }
        {
            TCanvas *c = noteCanvas(Form("c_mass_rc_%d", s));
            double top = 1.45 * std::max(rcSelected->GetMaximum(), genSelected->GetMaximum());
            noteFrame(c, 0.995, 0, 1.045, top, "M_{KK} [GeV/c^{2}]", "Normalized");
            noteHist(rcSelected, 1, false);
            rcSelected->SetLineStyle(1);
            genSelected->Draw("HIST SAME");
            rcSelected->Draw("HIST SAME");
            noteCutLine(1.00, 0, 0.6 * top);
            noteCutLine(1.04, 0, 0.6 * top);
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(genSelected, "Generated mass", "l");
            legend->AddEntry(rcSelected, "Reconstructed mass", "l");
            legend->Draw();
            noteLabel(sampleLine[s], "Embedding, selected pairs");
            c->Print(Form("mass_reconstructed_%s.pdf", sample[s]));
        }
        {
            TCanvas *c = noteCanvas(Form("c_mass_shift_%d", s));
            noteFrame(c, -25, 0, 25, 1.45 * shift->GetMaximum(), "Reconstructed #minus generated M_{KK} [MeV/c^{2}]", "Normalized");
            noteHist(shift, 0, false);
            shift->SetLineStyle(1);
            shift->Draw("HIST SAME");
            noteLabel(sampleLine[s], "Embedding, selected pairs");
            noteText(0.93, 0.915, Form("Mean = %.1f MeV/c^{2}", shift->GetMean()), 33);
            noteText(0.93, 0.865, Form("RMS = %.1f MeV/c^{2}", shift->GetRMS()), 33);
            c->Print(Form("mass_shift_%s.pdf", sample[s]));
        }

        // -----------------------------------------------------------------------------
        // The data mass spectrum fitted with the Voigtian and with the embedded template
        // -----------------------------------------------------------------------------
        {
            TFile *yieldFile = TFile::Open(Form("../../results/%s/output/nominal/yield_2d/yield_2d.root", sample[s]));
            TH1D *massData = (TH1D *)yieldFile->Get("mass_all");
            massData->SetDirectory(0);
            TFile *effFile = TFile::Open(Form("../../results/%s/output/nominal/mc_efficiency/mc_efficiency.root", sample[s]));
            TH1D *templ = (TH1D *)effFile->Get("rc_mass");
            templ->SetDirectory(0);
            templ->Scale(1.0 / templ->Integral());
            binWidth = massData->GetXaxis()->GetBinWidth(1);
            double fitMassMax = massData->GetXaxis()->GetXmax();

            TF1 *fit[2];       // 0 Voigtian, 1 template
            TF1 *background[2];
            double yield[2], yieldErr[2], chi2[2];
            int ndf[2];
            for (int k = 0; k < 2; k++)
            {
                signalTemplate = k == 1 ? templ : 0;
                fit[k] = new TF1(Form("fit_%d_%d", s, k), totalShape, fitMassMin, fitMassMax, 7);
                fit[k]->SetParameters(50, 1.019, 0.004, phiWidth, 50, 1, 5);
                fit[k]->FixParameter(3, phiWidth);
                fit[k]->SetParLimits(1, 1.010, 1.030);
                fit[k]->SetParLimits(2, 0.0005, 0.02);
                if (k == 1) fit[k]->FixParameter(2, 0.001); // not used with the template
                massData->Fit(fit[k], "WLSRQI0");
                // signal inside the mass window, and a chi2 from the bin integrals
                yield[k] = 0;
                chi2[k] = 0;
                ndf[k] = -(k == 0 ? 6 : 5);
                for (int b = 1; b <= massData->GetNbinsX(); b++)
                {
                    double low = massData->GetXaxis()->GetBinLowEdge(b), high = massData->GetXaxis()->GetBinUpEdge(b);
                    double expected = fit[k]->Integral(low, high) / binWidth;
                    if (massData->GetBinError(b) > 0)
                    {
                        chi2[k] += std::pow((massData->GetBinContent(b) - expected) / massData->GetBinError(b), 2);
                        ndf[k]++;
                    }
                }
                if (k == 0)
                {
                    // Voigtian: fraction of the line shape inside the window (sum over 4000 steps)
                    double fraction = 0;
                    for (int step = 0; step < 4000; step++)
                    {
                        double m = 1.00 + 0.04 * (step + 0.5) / 4000;
                        fraction += TMath::Voigt(m - fit[k]->GetParameter(1), fit[k]->GetParameter(2), phiWidth) * 0.04 / 4000;
                    }
                    yield[k] = fit[k]->GetParameter(0) * fraction;
                }
                else
                {
                    double shiftMass = fit[k]->GetParameter(1) - templateMass;
                    yield[k] = fit[k]->GetParameter(0) * templateFraction(1.00 - shiftMass, 1.04 - shiftMass);
                }
                yieldErr[k] = yield[k] * fit[k]->GetParError(0) / fit[k]->GetParameter(0);
                background[k] = new TF1(Form("background_%d_%d", s, k), backgroundShape, fitMassMin, fitMassMax, 3);
                background[k]->SetParameters(fit[k]->GetParameter(4), fit[k]->GetParameter(5), fit[k]->GetParameter(6));
                fprintf(numbers, "mass fit, %-9s: signal in the window %.2f +- %.2f, mass %.2f MeV%s, chi2/ndf (bins with data) %.1f/%d\n", k == 0 ? "Voigtian" : "template", yield[k], yieldErr[k],
                        1000 * fit[k]->GetParameter(1), k == 0 ? Form(", sigma %.2f MeV", 1000 * fit[k]->GetParameter(2)) : Form(" (shift %+.2f MeV)", 1000 * (fit[k]->GetParameter(1) - templateMass)),
                        chi2[k], ndf[k]);
            }
            // the fitted functions as histograms in the data bins (the template function is a step function)
            TH1D *fitHist[2];
            for (int k = 0; k < 2; k++)
            {
                signalTemplate = k == 1 ? templ : 0;
                fitHist[k] = (TH1D *)massData->Clone(Form("fit_hist_%d_%d", s, k));
                fitHist[k]->Reset();
                for (int b = 1; b <= massData->GetNbinsX(); b++)
                {
                    double low = massData->GetXaxis()->GetBinLowEdge(b), high = massData->GetXaxis()->GetBinUpEdge(b);
                    fitHist[k]->SetBinContent(b, fit[k]->Integral(low, high) / binWidth);
                }
            }
            TCanvas *c = noteCanvas(Form("c_mass_fit_%d", s));
            double xHigh = s == 0 ? 1.12 : 1.07;
            double top = 0;
            for (int b = 1; b <= massData->GetNbinsX(); b++) top = std::max(top, massData->GetBinContent(b) + massData->GetBinError(b));
            noteFrame(c, 0.985, 0, xHigh, 1.5 * top, "M_{KK} [GeV/c^{2}]", Form("Weighted pairs / %.1f MeV/c^{2}", 1000 * binWidth));
            noteHist(massData, 0, true);
            noteHist(fitHist[0], 2, false);
            fitHist[0]->SetLineStyle(1);
            noteHist(fitHist[1], 1, false);
            fitHist[1]->SetLineStyle(1);
            noteFunction(background[1], 1, 2);
            background[1]->SetRange(fitMassMin, xHigh);
            background[1]->Draw("SAME");
            fitHist[0]->Draw("HIST SAME");
            fitHist[1]->Draw("HIST SAME");
            massData->Draw("E1 SAME");
            TLegend *legend = noteLegend(0.47, 0.925 - 0.051 * 4, 0.93, 0.925);
            legend->AddEntry(massData, "Data, pileup weighted", "lep");
            legend->AddEntry(fitHist[0], Form("Voigtian: S_{win} = %.1f #pm %.1f", yield[0], yieldErr[0]), "l");
            legend->AddEntry(fitHist[1], Form("Embedding: S_{win} = %.1f #pm %.1f", yield[1], yieldErr[1]), "l");
            legend->AddEntry(background[1], "Background (embedding fit)", "l");
            legend->Draw();
            noteLabel(sampleLine[s]);
            c->Print(Form("mass_template_fit_%s.pdf", sample[s]));

            // -------------------------------------------------------------------------
            // Does the data want a wider peak than the embedding gives? The template is convolved with
            // a Gaussian of width sigma_extra and the fit is repeated (yield, mass shift and background
            // free). The change of -2 ln L against sigma_extra = 0 is drawn.
            // -------------------------------------------------------------------------
            {
                const int nSteps = 13;
                TGraph *scan = new TGraph();
                double reference = 0, lowest = 0, lowestSigma = 0;
                fprintf(numbers, "extra smearing of the template: sigma_extra [MeV], change of -2 ln L\n ");
                for (int step = 0; step < nSteps; step++)
                {
                    double sigmaExtra = 0.0005 * step; // GeV/c^2: 0 to 6 MeV in steps of 0.5 MeV
                    TH1D *smeared = (TH1D *)templ->Clone(Form("smeared_%d_%d", s, step));
                    if (sigmaExtra > 0)
                    {
                        smeared->Reset();
                        for (int b = 1; b <= templ->GetNbinsX(); b++)
                        {
                            double sum = 0;
                            for (int k = 1; k <= templ->GetNbinsX(); k++)
                            {
                                double distance = (templ->GetBinCenter(b) - templ->GetBinCenter(k)) / sigmaExtra;
                                if (std::abs(distance) < 6) sum += templ->GetBinContent(k) * std::exp(-0.5 * distance * distance);
                            }
                            smeared->SetBinContent(b, sum);
                        }
                        smeared->Scale(1.0 / smeared->Integral());
                    }
                    signalTemplate = smeared;
                    TF1 *smearedFit = new TF1(Form("smeared_fit_%d_%d", s, step), totalShape, fitMassMin, fitMassMax, 7);
                    for (int par = 0; par < 7; par++) smearedFit->SetParameter(par, fit[1]->GetParameter(par));
                    smearedFit->FixParameter(3, phiWidth);
                    smearedFit->FixParameter(2, 0.001);
                    smearedFit->SetParLimits(1, 1.010, 1.030);
                    TFitResultPtr result = massData->Fit(smearedFit, "WLSRQI0");
                    double twoNll = 2 * result->MinFcnValue();
                    if (step == 0) reference = twoNll;
                    if (step == 0 || twoNll - reference < lowest)
                    {
                        lowest = twoNll - reference;
                        lowestSigma = 1000 * sigmaExtra;
                    }
                    scan->SetPoint(step, 1000 * sigmaExtra, twoNll - reference);
                    fprintf(numbers, " (%.1f, %+.2f)", 1000 * sigmaExtra, twoNll - reference);
                }
                fprintf(numbers, "\n  lowest at sigma_extra = %.1f MeV, change %.2f\n", lowestSigma, lowest);
                signalTemplate = 0;
                TCanvas *cScan = noteCanvas(Form("c_smearing_scan_%d", s));
                double yLow = std::min(-1.5, 1.3 * lowest), yHigh = 12;
                double xHigh = s == 0 ? 6 : 3; // the incoherent curve leaves the frame before 3 MeV
                noteFrame(cScan, 0, yLow, xHigh, yHigh, "Additional Gaussian smearing #sigma_{extra} [MeV/c^{2}]", "Change of #minus2 ln L");
                TLine *zero = new TLine(0, 0, xHigh, 0);
                zero->SetLineColor(noteColor(5));
                zero->SetLineStyle(2);
                zero->Draw();
                TLine *oneSigma = new TLine(0, 1, xHigh, 1);
                oneSigma->SetLineColor(noteColor(5));
                oneSigma->SetLineStyle(3);
                oneSigma->Draw();
                noteGraph(scan, 0);
                scan->Draw("LP SAME");
                noteLabel(sampleLine[s], "Template convolved with a Gaussian");
                cScan->Print(Form("mass_smearing_scan_%s.pdf", sample[s]));
            }
            signalTemplate = 0;
        }

        // -----------------------------------------------------------------------------
        // Kaons, ZDC rates and vertex of the selected pairs: embedding against data
        // -----------------------------------------------------------------------------
        const int nComparisons = 8;
        const char *mcName[nComparisons] = {"mc_nhits_fit", "mc_nhits_dedx", "mc_kaon_pt", "mc_kaon_eta", "mc_sel_rate", "mc_sel_east", "mc_sel_west", "mc_sel_vz"};
        const char *dataName[nComparisons] = {"data_nhits_fit", "data_nhits_dedx", "data_kaon_pt", "data_kaon_eta", "data_sel_rate", "data_sel_east", "data_sel_west", "data_sel_vz"};
        const char *fileName[nComparisons] = {"kaon_nhits_fit", "kaon_nhits_dedx", "kaon_pt", "kaon_eta", "zdc_rate", "zdc_east", "zdc_west", "vz_selected"};
        const char *xTitle[nComparisons] = {"Kaon N_{fit}", "Kaon dE/dx hits", "Kaon p_{T} [GeV/c]", "Kaon #eta", "ZDC coincidence rate [kHz]", "ZDC East rate [kHz]", "ZDC West rate [kHz]",
                                            "Reconstructed V_{z} [cm]"};
        const char *yTitle[nComparisons] = {"Kaons / 2 hits", "Kaons / 2 hits", "Kaons / bin", "Kaons / 0.15", "Pairs / 0.4 kHz", "Pairs / 2 kHz", "Pairs / 2 kHz", "Pairs / 5 cm"};
        for (int k = 0; k < nComparisons; k++)
        {
            TH1D *mc = (TH1D *)file->Get(mcName[k]);
            TH1D *data = (TH1D *)file->Get(dataName[k]);
            drawComparison(mc, data, xTitle[k], yTitle[k], Form("%s_%s", fileName[k], sample[s]), sampleLine[s], fileName[k]);
        }
    }
    fclose(numbers);
}
