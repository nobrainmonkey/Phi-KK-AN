// Pair-pT panel of step2_incoherent/unfolding/unfolding.C, for both input spectra.
// The open triangle shows the other matched response and prior.
#include "unfolding.C"

void unfolding_pt(bool bestB=false)
{
    gStyle->SetOptStat(0); gStyle->SetPalette(kCool); gStyle->SetPaintTextFormat(".4f");
    const int nb=2;
    const double xMin=.095,xMax=.305;
    for(TString folder: {"","equal_pt2/"}) for(int m=bestB?1:0;m<2;m++) {
        TString suffix=bestB?"_best_b":m?"_flat_pt":"";
        TFile file(folder+"unfolding"+suffix+".root");
        TFile alt(folder+(m?"unfolding.root":"unfolding_flat_pt.root"));
        TFile projected("../"+folder+"bin_by_bin_2d"+suffix+".root");
        const int nIter=file.Get<TParameter<int>>("nIter")->GetVal();
        auto hDN=file.Get<TH1D>("dN_dpt");
        auto hDNAlt=alt.Get<TH1D>("dN_dpt");
        auto hBBB_dN=file.Get<TH1D>("bbb_dN_dpt");
        auto hBBB2_dN=projected.Get<TH1D>("dN_dpt");
        auto hRatioBBB=file.Get<TH1D>("ratio_to_bbb_pt");
        auto hCorrMat=file.Get<TH2D>("corr_pt");
        if(!hDN||!hDNAlt||!hBBB_dN||!hBBB2_dN||!hRatioBBB||!hCorrMat) throw std::runtime_error("Missing MC corrected spectra");
        const char *title=bestB?"Intermediate #phi, scan minimum":m?"Intermediate #phi, flat p_{T} MC":"Intermediate #phi, combined MC";
        TString plotName=folder+"unfolding_pt"+suffix;
        TGraphErrors *gBBB  = new TGraphErrors(nb);
        TGraphErrors *gBBB2 = new TGraphErrors(nb);
        TGraphErrors *gUnf  = new TGraphErrors(nb);
        TGraphErrors *gAlt  = new TGraphErrors(nb);
        TGraphErrors *gRat  = new TGraphErrors(nb);
        TGraphErrors *gRat2 = new TGraphErrors(nb);

        for (int b = 1; b <= nb; b++) {
            double x = hDN->GetBinCenter(b);
            double w = hDN->GetBinWidth(b);
            double dx = .005;

            gBBB->SetPoint(b - 1, x - 1.5 * dx, hBBB_dN->GetBinContent(b));
            gBBB->SetPointError(b - 1, 0, hBBB_dN->GetBinError(b));

            gBBB2->SetPoint(b - 1, x - 0.3 * dx, hBBB2_dN->GetBinContent(b));
            gBBB2->SetPointError(b - 1, 0, hBBB2_dN->GetBinError(b));

            gUnf->SetPoint(b - 1, x + 0.9 * dx, hDN->GetBinContent(b));
            gUnf->SetPointError(b - 1, 0, hDN->GetBinError(b));

            gAlt->SetPoint(b - 1, x + 1.9 * dx, hDNAlt->GetBinContent(b));
            gAlt->SetPointError(b - 1, 0, 0);

            gRat->SetPoint(b - 1, x, hRatioBBB->GetBinContent(b));
            gRat->SetPointError(b - 1, 0.5 * w, 0);

            gRat2->SetPoint(b - 1, x, hBBB2_dN->GetBinContent(b)/hBBB_dN->GetBinContent(b));
            gRat2->SetPointError(b - 1, 0, 0);
        }

        TCanvas *c = new TCanvas(Form("c_%s", "pt"), Form("Intermediate Unfolding %s", "pt"), 1360, 640);
        TPad *pLT = new TPad(Form("pLT_%s", "pt"), "", 0.0, 0.32, 0.50, 1.0);
        pLT->SetLeftMargin(0.16); pLT->SetRightMargin(0.04); pLT->SetTopMargin(0.10); pLT->SetBottomMargin(0.02); pLT->Draw();
        TPad *pLB = new TPad(Form("pLB_%s", "pt"), "", 0.0, 0.0, 0.50, 0.32);
        pLB->SetLeftMargin(0.16); pLB->SetRightMargin(0.04); pLB->SetTopMargin(0.03); pLB->SetBottomMargin(0.30); pLB->Draw();
        TPad *pR  = new TPad(Form("pR_%s", "pt"),  "", 0.50, 0.0, 1.0, 1.0);
        pR->SetLeftMargin(0.26); pR->SetRightMargin(0.15); pR->SetTopMargin(0.10); pR->SetBottomMargin(0.18); pR->Draw();

        pLT->cd();
        TH1D *fTop = new TH1D(Form("fTop_%s", "pt"), Form("%s;%s;%s", title, "pair p_{T} [GeV/c]", "dN/dp_{T} [(GeV/c)^{-1}]"), 10, xMin, xMax);
        fTop->SetMinimum(0);
        fTop->SetMaximum(9200.);
        fTop->GetXaxis()->SetLabelSize(0);
        fTop->GetYaxis()->SetTitleSize(0.055);
        fTop->GetYaxis()->SetTitleOffset(1.35);
        fTop->GetYaxis()->SetLabelSize(0.046);
        fTop->Draw();

        for (int b = 1; b < nb; b++) {
            double edge = hDN->GetBinLowEdge(b + 1);
            TLine *l = new TLine(edge, 0, edge, 9200.);
            l->SetLineStyle(3);
            l->SetLineColor(kGray + 1);
            l->Draw();
        }

        gBBB->SetMarkerStyle(20);  gBBB->SetMarkerSize(1.10);  gBBB->SetMarkerColor(kBlack);     gBBB->SetLineColor(kBlack);     gBBB->SetLineWidth(2);  gBBB->Draw("P SAME");
        gBBB2->SetMarkerStyle(22); gBBB2->SetMarkerSize(1.15); gBBB2->SetMarkerColor(kGreen + 2); gBBB2->SetLineColor(kGreen + 2); gBBB2->SetLineWidth(2); gBBB2->Draw("P SAME");
        gUnf->SetMarkerStyle(21);  gUnf->SetMarkerSize(1.05);  gUnf->SetMarkerColor(kRed + 1);   gUnf->SetLineColor(kRed + 1);   gUnf->SetLineWidth(2);  gUnf->Draw("P SAME");
        gAlt->SetMarkerStyle(26);  gAlt->SetMarkerSize(1.00);  gAlt->SetMarkerColor(kBlue + 1);  gAlt->Draw("P SAME");

        TLegend *leg = new TLegend(.55,.59,.95,.88);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.036);
        leg->AddEntry(gBBB, "1-D bin-by-bin", "pe");
        leg->AddEntry(gBBB2, "2-D projected", "pe");
        leg->AddEntry(gUnf, Form("Unfolded, iteration %d", nIter), "pe");
        leg->AddEntry(gAlt, m ? "Unfolded, combined MC" : "Unfolded, flat MC", "p");
        leg->Draw();

        pLB->cd();
        TH1D *fBot = new TH1D(Form("fBot_%s", "pt"), Form(";%s;Ratio to 1-D BBB", "pair p_{T} [GeV/c]"), 10, xMin, xMax);
        fBot->SetMinimum(0.85);
        fBot->SetMaximum(1.20);
        fBot->GetXaxis()->SetTitleSize(0.11);
        fBot->GetXaxis()->SetLabelSize(0.10);
        fBot->GetYaxis()->SetTitleSize(0.10);
        fBot->GetYaxis()->SetTitleOffset(0.68);
        fBot->GetYaxis()->SetLabelSize(0.09);
        fBot->GetYaxis()->SetNdivisions(505);
        fBot->Draw();

        TLine *unity = new TLine(xMin, 1.0, xMax, 1.0);
        unity->SetLineStyle(2);
        unity->SetLineColor(kGray + 2);
        unity->Draw();

        gRat->SetMarkerStyle(21);  gRat->SetMarkerSize(1.05);  gRat->SetMarkerColor(kRed + 1);   gRat->SetLineColor(kRed + 1);   gRat->SetLineWidth(2); gRat->Draw("P SAME");
        gRat2->SetMarkerStyle(22); gRat2->SetMarkerSize(1.15); gRat2->SetMarkerColor(kGreen + 2); gRat2->Draw("P SAME");

        pR->cd();
        hCorrMat->SetMinimum(-0.5);
        hCorrMat->SetMaximum(1.0);
        hCorrMat->GetXaxis()->SetLabelSize(0.032);
        hCorrMat->GetYaxis()->SetLabelSize(0.026);
        hCorrMat->GetXaxis()->LabelsOption("h");
        hCorrMat->GetXaxis()->SetTitleOffset(1.6);
        hCorrMat->GetYaxis()->SetTitleOffset(3.0);
        hCorrMat->SetMarkerSize(1.45);
        hCorrMat->Draw("COLZ TEXT");

        c->Print(plotName+".pdf");
        c->Print(plotName+".png");
        delete c;
    }
}
