// From folding/: root -l -b -q folding_checks.C
// Pair pT panels from step1_coherent/folding/{folding,folding_samples}.C.
// A is the response. Fold both B spectra independently through each A.
// Shared terms include the fractional PID probability on the reco side.
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include <stdexcept>

void folding_checks(bool bestB=false)
{
    for(TString folder: {"","equal_pt2/"}) {
        TFile full(folder+(bestB?"folding_best_b.root":"folding.root"));
        TFile samples(folder+(bestB?"folding_samples_best_b.root":"folding_samples.root"),"UPDATE");
        const char *tags[]={"combined",bestB?"best_b":"flat"};
        const char *labels[]={"Combined B",bestB?"Scan minimum B":"Flat p_{T} B"};
        const int nReco=2, nTruth=4, cases=2;
        TString observable="pair p_{T}", recoAxis="Reconstructed pair p_{T} [GeV/c]";
        for(int m=bestB?1:0;m<2;m++) {
            TString suffix=bestB ? "_best_b" : m ? "_flat_pt" : "", prefix=m && !bestB ? "flat_response/" : "";
            const char *responseLabel=bestB ? "scan minimum" : m ? "flat p_{T}" : "combined";
            auto dir=m ? samples.GetDirectory(bestB?"best_b_response":"flat_response") : (TDirectory*)&samples;
            auto hRec=full.Get<TH1D>(prefix+"hPtRec");
            auto hFolded=full.Get<TH1D>(prefix+"hFolded");
            auto hPctDiff=full.Get<TH1D>(prefix+"hPctDiff");
            auto &response=*dir->Get<TH2D>("hResponseA");
            auto recoEdges=hRec->GetXaxis()->GetXbins()->GetArray();
            double maxAbsPct=std::max(std::abs(hPctDiff->GetMinimum()),std::abs(hPctDiff->GetMaximum()));
            if(maxAbsPct>1.e-6) throw std::runtime_error("Full response does not close");
            TString plotName=folder+"folding"+suffix;
            {
            // Two-pad comparison plot: spectra on top, percent difference on bottom.
            TCanvas cComp("foldingClosure", "Folding closure check", 750, 650);
            TPad *pTop = new TPad("pTop", "", 0.0, 0.30, 1.0, 1.0);
            pTop->SetTopMargin(0.08);
            pTop->SetBottomMargin(0.02);
            pTop->SetLeftMargin(0.14);
            pTop->SetRightMargin(0.05);
            pTop->Draw();
            pTop->cd();

            hRec->SetStats(false);
            hRec->SetTitle("Intermediate " + observable + " closure (" + responseLabel + ");;Weighted pairs");
            hRec->SetLineColor(kBlack);
            hRec->SetMarkerColor(kBlack);
            hRec->SetMarkerStyle(20);
            hRec->SetLineWidth(2);
            hRec->GetXaxis()->SetLabelSize(0);
            hRec->GetYaxis()->SetTitleSize(0.05);
            hRec->GetYaxis()->SetLabelSize(0.045);
            hRec->GetYaxis()->SetRangeUser(0.0, 1.25 * std::max(hRec->GetMaximum(), hFolded->GetMaximum()));
            hRec->Draw("E1");

            hFolded->SetLineColor(kRed + 1);
            hFolded->SetMarkerColor(kRed + 1);
            hFolded->SetMarkerStyle(24);
            hFolded->SetMarkerSize(1.2);
            hFolded->SetLineWidth(2);
            hFolded->SetLineStyle(2);
            hFolded->Draw("E1 SAME");

            TLegend leg(0.16, 0.72, 0.47, 0.88);
            leg.SetBorderSize(0);
            leg.SetFillStyle(0);
            leg.AddEntry(hRec, "Direct MC", "lep");
            leg.AddEntry(hFolded, "Folded MC", "lep");
            leg.Draw();

            cComp.cd();
            TPad *pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, 0.30);
            pBot->SetTopMargin(0.03);
            pBot->SetBottomMargin(0.32);
            pBot->SetLeftMargin(0.14);
            pBot->SetRightMargin(0.05);
            pBot->SetGridy(true);
            pBot->Draw();
            pBot->cd();

            double yLim = std::max(1.0, 1.3 * maxAbsPct);
            hPctDiff->SetStats(false);
            hPctDiff->SetTitle(";" + recoAxis + ";(Fold - Rec) / Rec (%)");
            hPctDiff->SetMarkerColor(kRed + 1);
            hPctDiff->SetMarkerStyle(20);
            hPctDiff->GetYaxis()->SetRangeUser(-yLim, yLim);
            hPctDiff->GetYaxis()->SetNdivisions(505);
            hPctDiff->GetYaxis()->CenterTitle(true);
            hPctDiff->GetYaxis()->SetTitleSize(0.080);
            hPctDiff->GetYaxis()->SetTitleOffset(0.60);
            hPctDiff->GetYaxis()->SetLabelSize(0.10);
            hPctDiff->GetXaxis()->SetTitleSize(0.12);
            hPctDiff->GetXaxis()->SetLabelSize(0.11);
            hPctDiff->Draw("P");

            TLine zeroLine(recoEdges[0], 0.0, recoEdges[nReco], 0.0);
            zeroLine.SetLineStyle(2);
            zeroLine.SetLineColor(kGray + 2);
            zeroLine.Draw("SAME");

            cComp.Print(plotName + "_closure.pdf");
            cComp.Print(plotName + "_closure.png");


            }
            dir->cd();
            plotName=folder+"folding_samples"+suffix;
            TH1D *genB[2], *recB[2];
            TH2D *crossB[2];
            for(int c=0;c<2;c++){
                genB[c]=samples.Get<TH1D>(Form("hGenB_%s",tags[c]));
                recB[c]=samples.Get<TH1D>(Form("hRecB_%s",tags[c]));
                crossB[c]=samples.Get<TH2D>(Form("hCrossB_%s",tags[c]));
            }
            auto gg=samples.Get<TH2D>("hShared0");
            auto gs=samples.Get<TH2D>("hShared1");
            auto ss=samples.Get<TH2D>("hShared2");
            // Fold each B spectrum, then compare to its directly reconstructed yield.
            TH1D *folded[2], *ratio[2];
            for (int c = 0; c < cases; ++c) {
                folded[c] = new TH1D(Form("hFoldedB_%s",tags[c]),"Folded B",nReco,recoEdges);
                ratio[c] = new TH1D(Form("hClosureRatio_%s",tags[c]),"Closure;" + recoAxis + ";Folded / direct",nReco,recoEdges);
                std::printf("%s A, %s\n",responseLabel,labels[c]);
                for (int i = 1; i <= nReco; ++i) {
                    double prediction = 0, predictionVar = 0, sharedCov = 0;
                    for (int j = 1; j <= nTruth; ++j) {
                        double p = response.GetBinContent(i,j);
                        double g = genB[c]->GetBinContent(j);
                        prediction += p * g;
                        predictionVar += std::pow(g * response.GetBinError(i,j), 2)
                                       + std::pow(p * genB[c]->GetBinError(j), 2);
                        // B's direct count and B's truth include some of the same events.
                        sharedCov += p * crossB[c]->GetBinContent(i,j);
                    }
                    folded[c]->SetBinContent(i,prediction);
                    folded[c]->SetBinError(i,std::sqrt(predictionVar));
                    double direct = recB[c]->GetBinContent(i);
                    if (direct <= 0) { std::printf("Empty B reconstructed bin %d\n", i); return; }
                    double r = prediction / direct;
                    double var = predictionVar + std::pow(r * recB[c]->GetBinError(i), 2) - 2*r*sharedCov;
                    ratio[c]->SetBinContent(i,r);
                    ratio[c]->SetBinError(i,std::sqrt(std::max(0., var)) / direct);
                    std::printf("%.3f-%.3f  folded/direct = %.5f +/- %.5f\n",
                                recoEdges[i-1], recoEdges[i], r, ratio[c]->GetBinError(i));
                }
            }

            // Shift when changing B from combined to the alternative at fixed A.
            {
                const int c=1, ref=0;
                TH1D *shift = new TH1D(Form("hShiftFromCombined_%s",tags[c]),
                                       "Closure change;" + recoAxis + ";Percentage points",nReco,recoEdges);
                for (int i = 1; i <= nReco; ++i) {
                    double r = ratio[c]->GetBinContent(i), r0 = ratio[ref]->GetBinContent(i);
                    double cov = 0;
                    for (int j = 1; j <= nTruth; ++j) {
                        double p = response.GetBinContent(i,j);
                        // Shared A response uncertainty, then shared B truth and selected counts.
                        cov += std::pow(response.GetBinError(i,j),2) * genB[c]->GetBinContent(j) * genB[ref]->GetBinContent(j);
                        cov += p*p*gg->GetBinContent(1,j) - p*(r+r0)*gs->GetBinContent(i,j)
                               + r*r0*ss->GetBinContent(i,j);
                    }
                    cov /= recB[c]->GetBinContent(i) * recB[ref]->GetBinContent(i);
                    double var = std::pow(ratio[c]->GetBinError(i),2) + std::pow(ratio[ref]->GetBinError(i),2) - 2*cov;
                    shift->SetBinContent(i,100*(r-r0));
                    shift->SetBinError(i,100*std::sqrt(std::max(0.,var)));
                }
                shift->Write("",TObject::kOverwrite);
            }

            // Each row shows the direct and folded yields on the left and their ratio on the right.
            TCanvas canvas("closure","Intermediate folding closure",960,300*cases);
            canvas.Divide(2,cases);
            TLine unity(recoEdges[0],1,recoEdges[nReco],1);
            unity.SetLineStyle(2);
            // Show zero and unity on a common scale, allowing room for larger custom-slope errors.
            double ratioMax = 2.0;
            for (int c = 0; c < cases; ++c)
                for (int i = 1; i <= nReco; ++i)
                    ratioMax = std::max(ratioMax, 1.1*(ratio[c]->GetBinContent(i) + ratio[c]->GetBinError(i)));
            for (int c = 0; c < cases; ++c) {
                canvas.cd(2*c+1);
                recB[c]->SetTitle(labels[c]);
                recB[c]->SetStats(false);
                recB[c]->SetMinimum(0);
                recB[c]->SetMaximum(1.55*std::max(recB[c]->GetMaximum(),folded[c]->GetMaximum()));
                recB[c]->SetMarkerStyle(20);
                recB[c]->Draw("E1");
                folded[c]->SetLineColor(kRed+1);
                folded[c]->SetLineWidth(2);
                folded[c]->Draw("HIST SAME");
                TLegend legend(0.13,0.72,0.84,0.88);
                legend.SetBorderSize(0);
                legend.AddEntry(recB[c],"Direct B","lep");
                legend.AddEntry(folded[c],Form("Folded with %s response", responseLabel),"l");
                legend.DrawClone();

                // Use a common ratio scale for the best-fit cases.
                canvas.cd(2*c+2);
                ratio[c]->SetStats(false);
                ratio[c]->SetTitle(Form("%s closure: %s",labels[c],observable.Data()));
                ratio[c]->SetMarkerStyle(20);
                ratio[c]->SetMinimum(0.0);
                ratio[c]->SetMaximum(ratioMax);
                ratio[c]->Draw("E1");
                unity.DrawClone("SAME");

                // Center each label on its bin and stagger neighboring labels for readability.
                TLatex label;
                label.SetTextFont(42);
                label.SetTextSize(0.043);
                for (int i = 1; i <= nReco; ++i) {
                    double value = ratio[c]->GetBinContent(i);
                    double error = ratio[c]->GetBinError(i);
                    double gap = 0.045 * ratioMax;
                    bool above = (i % 2 == 1);
                    double y = above ? value + error + gap : value - error - gap;
                    label.SetTextAlign(above ? 21 : 23);
                    label.DrawLatex(ratio[c]->GetBinCenter(i), y,
                                    Form("%.3f #pm %.3f", value, error));
                }
            }
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");
            for(int c=0;c<2;c++) { folded[c]->Write("",TObject::kOverwrite); ratio[c]->Write("",TObject::kOverwrite); }
        }
    }
}
