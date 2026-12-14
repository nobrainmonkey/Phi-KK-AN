// root -l -b -q 'step16_mc_efficiency.C("nominal")'
// Step 16. Bin-by-bin efficiency in pair pT, integrated over the rapidity cut.
// The truth denominator requires generated y and Vz in acceptance. The reco
// numerator includes all selected pairs, including migrations and feed-in.
// pid_p multiplies only the selected weight. Keep the mass template before
// the window cut, and the PID efficiency as in incoherent step 16.
#include "McPairs.h"
#include "CombinedPt.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TROOT.h"

void step16_mc_efficiency(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "mc_efficiency");
    PhiPt::Spectra shapes(variation);
    const int models = PhiPt::models;
    TH1::SetDefaultSumw2(kTRUE);
    gStyle->SetOptStat(0);
    gROOT->cd();
    TH1D *mc[models], *rc[models], *noPid[models], *mass[models];
    double overlap[models][nPtBins+1] = {}, pidCross[models][nPtBins+1] = {};
    for (int m=0; m<models; ++m) {
        TString suffix = PhiPt::tag[m];
        mc[m] = new TH1D("mc_pt"+suffix,"generated;pair p_{T} [GeV/c];weighted pairs",nPtBins,ptEdges);
        rc[m] = new TH1D("rc_pt"+suffix,"selected;reconstructed pair p_{T} [GeV/c];weighted pairs",nPtBins,ptEdges);
        noPid[m] = new TH1D("rc_pt_no_pid"+suffix,"selected, no PID weight;reconstructed pair p_{T} [GeV/c];weighted pairs",nPtBins,ptEdges);
        mass[m] = new TH1D("rc_mass"+suffix,"selected, before the mass window;reconstructed M_{KK} [GeV/c^{2}];weighted pairs",
                           425,fitMassMin,fitMassMin+425*0.0005);
    }

    forEachMcPair(variation, [&](const McPair &pair) {
        const int j = mc[0]->FindFixBin(pair.truthPt);
        const int i = rc[0]->FindFixBin(pair.recoPt);
        if (pair.selected && (i<1 || i>nPtBins)) throw std::runtime_error("Unexpected reco bin");
        for (int m=0; m<models; ++m) {
            const double w = pair.weight * shapes.weight(m,pair.pt);
            if (pair.inside) mc[m]->Fill(pair.truthPt,w);
            if (pair.beforeMass) mass[m]->Fill(pair.mass,w*pair.pid);
            if (!pair.selected) continue;
            rc[m]->Fill(pair.recoPt,w*pair.pid);
            noPid[m]->Fill(pair.recoPt,w);
            pidCross[m][i] += w*w*pair.pid;
            if (pair.inside && i==j) overlap[m][i] += w*w*pair.pid;
        }
    });

    // Cov(N,D) counts only the pairs shared by numerator and denominator.
    auto ratio = [](TH1D *num, TH1D *den, const double *cross, const char *name, const char *title) {
        auto h = (TH1D*)num->Clone(name);
        h->SetTitle(title);
        h->Reset();
        for (int i=1; i<=nPtBins; ++i) {
            double d = den->GetBinContent(i);
            if (!(d>0)) throw std::runtime_error("Empty efficiency denominator");
            double e = num->GetBinContent(i)/d;
            double var = std::pow(num->GetBinError(i),2) + std::pow(e*den->GetBinError(i),2) - 2*e*cross[i];
            h->SetBinContent(i,e);
            h->SetBinError(i,std::sqrt(std::max(0.,var))/d);
        }
        return h;
    };

    for (int m=0; m<models; ++m) {
        TString path = outDir + "mc_efficiency" + PhiPt::tag[m];
        TFile file(path+".root","RECREATE");
        shapes.write(m);
        auto eff = ratio(rc[m],mc[m],overlap[m],"eff_pt","rc / mc;pair p_{T} [GeV/c];rc / mc");
        auto pid = ratio(rc[m],noPid[m],pidCross[m],"eff_pid_pt","PID efficiency;reconstructed pair p_{T} [GeV/c];#varepsilon_{PID}");
        eff->Write();
        pid->Write();
        mc[m]->Write("mc_pt");
        rc[m]->Write("rc_pt");
        mass[m]->Write("rc_mass");
        noPid[m]->Write("rc_pt_no_pid");
        double inWindow = mass[m]->Integral(mass[m]->FindBin(cutMassWindowLow+1e-6),mass[m]->FindBin(cutMassWindowHigh-1e-6));
        double total = mass[m]->Integral(1,mass[m]->FindBin(fitMassMax-1e-6));
        TParameter<double>("signal_tail_over_window",(total-inWindow)/inWindow).Write();

        FILE *summary = fopen(path+".txt","w");
        for (FILE *out : {stdout,summary}) {
            fprintf(out,"# MC efficiency, %s, variation %s, %s\n",sampleName,variation.Data(),PhiPt::label(m));
            fprintf(out,"PID weight pid_p on the selected pairs; PID efficiency alone = %.4f\n",rc[m]->Integral()/noPid[m]->Integral());
            fprintf(out,"\npair pT [GeV/c]       rc / mc                   PID efficiency alone\n");
            for (int b=1; b<=nPtBins; ++b)
                fprintf(out,"(%.7f, %.7f]   %.7f +- %.7f      %.4f\n",ptEdges[b-1],ptEdges[b],
                        eff->GetBinContent(b),eff->GetBinError(b),pid->GetBinContent(b));
        }
        fclose(summary);

        TCanvas canvas("canvas","",650,1000);
        canvas.Divide(1,2);
        // bottom row: PID efficiency alone
        canvas.cd(2);
        gPad->SetLeftMargin(0.13);
        gPad->SetTopMargin(0.10);
        pid->SetTitle("");
        pid->SetMarkerStyle(20);
        pid->SetMarkerColor(kRed + 1);
        pid->SetLineColor(kRed + 1);
        pid->SetMinimum(0.9);
        pid->SetMaximum(1.02);
        pid->GetYaxis()->SetTitleOffset(1.6);
        pid->Draw("E1");
        TLatex pidText;
        pidText.SetNDC();
        pidText.SetTextSize(0.035);
        pidText.DrawLatex(0.13, 0.93, Form("PID efficiency alone: #chi^{2}_{KK} #leq %g, #chi^{2}_{#pi#pi} #geq %g, from TOF kaons in data", cutChi2KKMax, cutChi2PiPiMin));

        // top row: rc / mc
        canvas.cd(1);
        gPad->SetLeftMargin(0.13);
        gPad->SetTopMargin(0.10);
        eff->SetTitle("");
        eff->SetMarkerStyle(20);
        eff->SetMarkerColor(kBlue + 1);
        eff->SetLineColor(kBlue + 1);
        eff->SetMinimum(0);
        eff->SetMaximum(1.5 * eff->GetMaximum());
        eff->GetYaxis()->SetTitleOffset(1.6);
        eff->Draw("E1");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.035);
        text.DrawLatex(0.13, 0.93, Form("%s MC, %s: selected (reco bin) / generated (true bin)", sampleName, variation.Data()));
        text.DrawLatex(0.17,0.84,Form("%s, |y| < %g",PhiPt::label(m),cutPairYMax));
        canvas.Print(path+".pdf");
    }
}
