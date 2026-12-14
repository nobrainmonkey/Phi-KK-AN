#include "../Intermediate.h"
// Run from step3_intermediate/unfolding/ after both bin_by_bin runs for each split:
//   root -l -b -q unfolding.C
//   root -l -b -q 'unfolding.C("equal_pt2")'
//   root -l -b -q 'unfolding.C("nominal",true)'   scan minimum, combined as reference
// Pair pT only. Nominal uses the original combined response and prior, one iteration.
// The two outer pT truth bins participate in every update, only j=2,3 are reported.
// With two measured bins their contributions cannot be determined independently.
// hPtRec/hRecoAll removes feed-in from truth y and Vz outside acceptance.
// Data-only errors at fixed MC response, including step 5's shared R covariance.
// No additional normalization. Both weightings use their own MC for the full chain.
// A separate check swaps only hPtGen, holding the response and feed-in fixed.
#include "TSystem.h"
#include "TROOT.h"
#include <stdexcept>
#include <memory>
#include "TFile.h"
#include "TParameter.h"
#include "TDirectory.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

// Run nIter iterations of D'Agostini unfolding and exact 3-term Jacobian propagation.
// Fills fiducial truth yields Tfid[1..nReco], folded prediction mHatFinal[1..nReco],
// and fiducial covariance cov[1..nReco][1..nReco] (using 1-based ROOT bin indexing).
void unfoldWithJacobian(const TH1D *hData, const TH2D *hResp, const TH1D *hPrior,
                        int fidStart, int nIter,
                        double Tfid[], double mHatFinal[], double cov[][12],
                        double cov12 = 0.0, bool printIter = false)
{
    const int nReco  = hResp->GetNbinsX();
    const int nTruth = hResp->GetNbinsY();

    double M[12]    = {};
    double Merr[12] = {};
    double eps[12]  = {};
    double T[12]    = {};
    double Tnew[12] = {};
    double mHat[12] = {};

    double U[12][12]    = {};
    double J[12][12]    = {};
    double Jnew[12][12] = {};

    for (int i = 1; i <= nReco; i++) {
        M[i]    = hData->GetBinContent(i);
        Merr[i] = hData->GetBinError(i);
    }

    for (int j = 1; j <= nTruth; j++) {
        T[j] = hPrior->GetBinContent(j);
        eps[j] = 0.0;
        for (int i = 1; i <= nReco; i++) {
            eps[j] += hResp->GetBinContent(i, j);
        }
    }

    for (int iter = 1; iter <= nIter; iter++) {

        // (a) Forward fold: mHat[i] = sum_j R_ij * T[j]
        for (int i = 1; i <= nReco; i++) {
            mHat[i] = 0.0;
            for (int j = 1; j <= nTruth; j++) {
                mHat[i] += hResp->GetBinContent(i, j) * T[j];
            }
        }

        // (b) Update truth: Tnew[j] = (T[j] / eps[j]) * sum_i (R_ij * M[i] / mHat[i])
        for (int j = 1; j <= nTruth; j++) {
            double sum = 0.0;
            for (int i = 1; i <= nReco; i++) {
                if (mHat[i] > 0.0) {
                    sum += hResp->GetBinContent(i, j) * M[i] / mHat[i];
                }
            }
            Tnew[j] = (eps[j] > 0.0) ? (T[j] / eps[j]) * sum : 0.0;
        }

        // (c) Compute U[j][i] and update Jacobian Jnew[j][m] = term1 + term2 - term3
        for (int j = 1; j <= nTruth; j++) {
            for (int i = 1; i <= nReco; i++) {
                U[j][i] = (eps[j] > 0.0 && mHat[i] > 0.0)
                              ? hResp->GetBinContent(i, j) * T[j] / (eps[j] * mHat[i])
                              : 0.0;
            }
        }
        for (int j = 1; j <= nTruth; j++) {
            for (int m = 1; m <= nReco; m++) {
                double term1 = U[j][m];
                double term2 = (T[j] > 0.0) ? (Tnew[j] / T[j]) * J[j][m] : 0.0;
                double term3 = 0.0;
                for (int i = 1; i <= nReco; i++) {
                    if (mHat[i] <= 0.0) continue;
                    double dMhat = 0.0;
                    for (int l = 1; l <= nTruth; l++) {
                        dMhat += hResp->GetBinContent(i, l) * J[l][m];
                    }
                    term3 += U[j][i] * (M[i] / mHat[i]) * dMhat;
                }
                Jnew[j][m] = term1 + term2 - term3;
            }
        }

        // (d) Copy Tnew -> T and Jnew -> J
        for (int j = 1; j <= nTruth; j++) {
            T[j] = Tnew[j];
            for (int m = 1; m <= nReco; m++) {
                J[j][m] = Jnew[j][m];
            }
        }

        if (printIter) {
            double sumFid = 0.0;
            printf("  Iter %d:", iter);
            for (int b = 1; b <= nReco; b++) {
                double val = T[fidStart + b - 1];
                sumFid += val;
                printf("  %6.1f", val);
            }
            printf("  | sum = %.1f\n", sumFid);
        }
    }

    // Final forward-folded prediction from T^(nIter)
    for (int i = 1; i <= nReco; i++) {
        mHatFinal[i] = 0.0;
        for (int j = 1; j <= nTruth; j++) {
            mHatFinal[i] += hResp->GetBinContent(i, j) * T[j];
        }
    }

    // Extract fiducial bins (b = 1..nReco -> truth bin j = fidStart + b - 1) and covariance
    for (int b1 = 1; b1 <= nReco; b1++) {
        int j1 = fidStart + b1 - 1;
        Tfid[b1] = T[j1];
        for (int b2 = 1; b2 <= nReco; b2++) {
            int j2 = fidStart + b2 - 1;
            // Diagonal errors already contain the common R term once.
            cov[b1][b2] = cov12 * (J[j1][1]*J[j2][2] + J[j1][2]*J[j2][1]);
            for (int m = 1; m <= nReco; m++) {
                cov[b1][b2] += J[j1][m] * J[j2][m] * Merr[m] * Merr[m];
            }
        }
    }
}


void unfolding(TString variation = "nominal", bool bestB = false)
{
    if (variation != "nominal" && variation != "equal_pt2")
        throw std::invalid_argument("Choose nominal or equal_pt2");
    const int nIter = Intermediate::iterations, nScan = 10, nb = 2;
    const TString folder = variation == "nominal" ? "" : "equal_pt2/";
    if (folder.Length() && gSystem->AccessPathName(folder) && gSystem->mkdir(folder,true))
        throw std::runtime_error("Cannot create equal_pt2");
    TFile fold("../folding/"+folder+"folding.root");
    std::unique_ptr<TFile> tuned;
    if (bestB) {
        tuned.reset(TFile::Open("../folding/"+folder+"folding_best_b.root"));
        if (!tuned || !tuned->Get("slopeB")) throw std::runtime_error("Missing best_b response");
    }
    TFile data("../../../results/intermediate/output/"+variation+"/yield_2d/yield_2d.root");
    auto raw = data.Get<TH1D>("proj_pt_sub");
    auto wout = data.Get<TH1D>("proj_pt_wout");
    auto sigma = data.Get<TParameter<double>>("R_sigma");
    if (fold.IsZombie() || !raw || !wout || !sigma || raw->GetNbinsX()!=nb)
        throw std::runtime_error("Missing data or folding inputs");
    double cov12 = wout->GetBinContent(1)*wout->GetBinContent(2)*std::pow(sigma->GetVal(),2);
    const TString suffixB = bestB ? "_best_b" : "";
    FILE *log = fopen(folder+"unfolding"+suffixB+".txt","w");
    if (!log) throw std::runtime_error("Cannot open text output");
    fprintf(log,"# MC correction only. Step 5 sideband yields. Pair pT (low,high] GeV/c. Iterations = %d.\n",nIter);
    fprintf(log,"# BBB errors include MC efficiency statistics. Unfolded errors use the data covariance at fixed response.\n");
    fprintf(log,"# Shared background covariance before feed-in correction = %.9g\n",cov12);
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".3f");
    gStyle->SetPalette(kCool);
    TCanvas diag("cDiag","Intermediate unfolding diagnostics",1260,bestB ? 450 : 860);
    diag.Divide(2,bestB ? 1 : 2);
    for (int m=0; m<(bestB ? 1 : 2); ++m) {
        const TString suffix = m ? "_flat_pt" : suffixB;
        const char *label = bestB ? "Scan minimum" : m ? "Flat p_{T}" : "Combined";
        TDirectory *src = bestB ? tuned.get() : m ? fold.GetDirectory("flat_response") : &fold;
        TDirectory *alt = bestB || m ? &fold : fold.GetDirectory("flat_response");
        if (!src || !alt) throw std::runtime_error("Missing response directory");
        auto resp = src->Get<TH2D>("hResponseNorm");
        auto prior = src->Get<TH1D>("hPtGen");
        auto inside = src->Get<TH1D>("hPtRec");
        auto all = src->Get<TH1D>("hRecoAll");
        auto other = alt->Get<TH1D>("hPtGen");
        auto altAll = alt->Get<TH1D>("hRecoAll");
        TFile bbb("../"+folder+"bin_by_bin"+suffix+".root");
        auto bin = bbb.Get<TH1D>("corrected_pt");
        auto density = bbb.Get<TH1D>("dN_dpt");
        auto eff = bbb.Get<TH1D>("rc_over_mc_pt");
        if (!resp || !prior || !inside || !all || !other || !altAll || !bin || !eff || !density ||
            resp->GetNbinsX()!=nb || resp->GetNbinsY()!=nb+2)
            throw std::runtime_error("Missing or inconsistent MC and bin-by-bin inputs");
        TDirectory::TContext detached(nullptr);
        auto copy = [&](const char *key) {return (TH1D*)raw->Clone(key);};
        auto input=copy("data_pt"), keep=copy("keep_pt"), corr=copy("corrected_pt");
        auto dn=copy("dN_dpt"), refold=copy("folded_pt"), ratio=copy("ratio_to_bbb_pt");
        auto swap=copy("swapped_prior_corrected_pt"), swapDN=copy("swapped_prior_dN_dpt");
        auto closure=copy("cross_closure_unfolded_pt"), closureBBB=copy("cross_closure_bbb_pt");
        auto covH = new TH2D("cov_pt","Yield covariance;Truth pair p_{T} bin;Truth pair p_{T} bin",2,.5,2.5,2,.5,2.5);
        auto corH = (TH2D*)covH->Clone("corr_pt");
        corH->SetTitle(Form("%s, iteration %d correlation",label,nIter));
        TH1D *scan[3], *rel[3];
        for(int b=1;b<=nb;b++) {
            if (!(all->GetBinContent(b)>0) || std::abs(bin->GetBinContent(b)*eff->GetBinContent(b)-raw->GetBinContent(b))>1e-9 ||
                std::abs(resp->GetXaxis()->GetBinLowEdge(b)-raw->GetBinLowEdge(b))>1e-12 ||
                std::abs(resp->GetYaxis()->GetBinLowEdge(b+1)-raw->GetBinLowEdge(b))>1e-12 ||
                std::abs(prior->GetBinContent(b+1)*eff->GetBinContent(b)-all->GetBinContent(b))>1.e-6)
                throw std::runtime_error("Inconsistent data or MC bin");
            const double k=inside->GetBinContent(b)/all->GetBinContent(b);
            keep->SetBinContent(b,k); keep->SetBinError(b,0);
            input->SetBinContent(b,k*raw->GetBinContent(b)); input->SetBinError(b,k*raw->GetBinError(b));
            TString lbl=Form("%.4f-%.4f",raw->GetBinLowEdge(b),raw->GetBinLowEdge(b+1));
            for(auto h : {covH,corH}) {
                h->GetXaxis()->SetBinLabel(b,lbl); h->GetYaxis()->SetBinLabel(b,lbl);
            }
            scan[b]=new TH1D(Form("yield_pt_bin%d",b),lbl,nScan,.5,nScan+.5);
            rel[b]=new TH1D(Form("relErr_pt_bin%d",b),lbl,nScan,.5,nScan+.5);
        }
        const double off=cov12*keep->GetBinContent(1)*keep->GetBinContent(2);
        double t[12]={},pred[12]={},cov[12][12]={}, u[12]={},tmp[12]={},cu[12][12]={};
        unfoldWithJacobian(input,resp,prior,2,nIter,t,pred,cov,off,true);
        unfoldWithJacobian(input,resp,other,2,nIter,u,tmp,cu,off);
        if(bestB) fprintf(log,"# best_b %.10g, held fixed in errors. Swapped prior and closure reference use the original combined spectrum.\n",src->Get<TParameter<double>>("slopeB")->GetVal());
        fprintf(log,"\n%s    (response and prior matched unless noted)\n",bestB?"best_b":m?"flat":"combined");
        fprintf(log,"pT interval            raw S +- err       rc/mc     BBB +- err        unfolded +- err     unfolded/BBB   BBB dN/dpt +- err   unfolded dN/dpt +- err   swapped prior only +- err\n");
        double maxPull=0;
        for(int b=1;b<=nb;b++) {
            double err=std::sqrt(cov[b][b]),width=raw->GetBinWidth(b);
            corr->SetBinContent(b,t[b]); corr->SetBinError(b,err);
            dn->SetBinContent(b,t[b]/width); dn->SetBinError(b,err/width);
            ratio->SetBinContent(b,t[b]/bin->GetBinContent(b)); ratio->SetBinError(b,0);
            refold->SetBinContent(b,pred[b]); refold->SetBinError(b,0);
            swap->SetBinContent(b,u[b]); swap->SetBinError(b,std::sqrt(cu[b][b]));
            swapDN->SetBinContent(b,u[b]/width); swapDN->SetBinError(b,std::sqrt(cu[b][b])/width);
            maxPull=std::max(maxPull,std::abs(input->GetBinContent(b)-pred[b])/input->GetBinError(b));
            for(int j=1;j<=nb;j++) {
                covH->SetBinContent(b,j,cov[b][j]);
                corH->SetBinContent(b,j,cov[b][j]/std::sqrt(cov[b][b]*cov[j][j]));
            }
            fprintf(log,"(%.7f,%.7f]  %.4f +- %.4f  %.7f  %7.2f +- %6.2f  %7.2f +- %6.2f    %.5f       %7.2f +- %7.2f   %7.2f +- %7.2f     %.2f +- %.2f\n",
                raw->GetBinLowEdge(b),raw->GetBinLowEdge(b+1),raw->GetBinContent(b),raw->GetBinError(b),eff->GetBinContent(b),
                bin->GetBinContent(b),bin->GetBinError(b),t[b],err,ratio->GetBinContent(b),density->GetBinContent(b),density->GetBinError(b),
                dn->GetBinContent(b),dn->GetBinError(b),u[b],swap->GetBinError(b));
        }
        fprintf(log,"Unfolded sum %.2f +- %.2f   correlation %.5f   max refold residual in data errors %.6f\n",
            t[1]+t[2],std::sqrt(covH->Integral()),corH->GetBinContent(1,2),maxPull);
        fprintf(log,"Iteration   lower +- error       upper +- error\n");
        for(int it=1;it<=nScan;it++) {
            unfoldWithJacobian(input,resp,prior,2,it,u,tmp,cu,off);
            for(int b=1;b<=nb;b++) {
                scan[b]->SetBinContent(it,u[b]); scan[b]->SetBinError(it,std::sqrt(cu[b][b]));
                rel[b]->SetBinContent(it,100*std::sqrt(cu[b][b])/u[b]);
            }
            fprintf(log,"%2d      %8.3f +- %7.3f     %8.3f +- %7.3f\n",it,u[1],std::sqrt(cu[1][1]),u[2],std::sqrt(cu[2][2]));
        }

        // Both tests include the reco acceptance fraction. The alternate spectrum
        // reweights the same simulated events and is a shape test only.
        TH1D pseudo(*input);
        pseudo.SetDirectory(nullptr);
        for(int test=0;test<=1;test++) {
            auto reco=test?altAll:all;
            auto truth=test?other:prior;
            for(int b=1;b<=nb;b++) pseudo.SetBinContent(b,reco->GetBinContent(b)*keep->GetBinContent(b));
            unfoldWithJacobian(&pseudo,resp,prior,2,nIter,u,tmp,cu);
            for(int b=1;b<=nb;b++) {
                double unf=u[b]/truth->GetBinContent(b+1);
                double bb=reco->GetBinContent(b)/eff->GetBinContent(b)/truth->GetBinContent(b+1);
                if (!test && (std::abs(unf-1)>1e-9 || std::abs(bb-1)>1e-9))
                    throw std::runtime_error("Same-spectrum closure failed");
                if(test) {
                    closure->SetBinContent(b,unf); closure->SetBinError(b,0);
                    closureBBB->SetBinContent(b,bb); closureBBB->SetBinError(b,0);
                    fprintf(log,"Other spectrum as pseudodata, bin %d, corrected/truth: BBB %.6f  unfolded %.6f\n",b,bb,unf);
                }
            }
        }

        corr->SetTitle(Form("Unfolded yield (Iter %d);pair p_{T} [GeV/c];#phi per bin",nIter));
        dn->SetTitle("Unfolded spectrum;pair p_{T} [GeV/c];dN/dp_{T} [(GeV/c)^{-1}]");
        ratio->SetTitle("Unfolded / bin-by-bin;pair p_{T} [GeV/c];Ratio");
        keep->SetTitle("Truth acceptance fraction;reconstructed pair p_{T} [GeV/c];hPtRec / hRecoAll");
        swap->SetTitle("Starting prior swapped;pair p_{T} [GeV/c];#phi per bin");
        swapDN->SetTitle("Starting prior swapped;pair p_{T} [GeV/c];dN/dp_{T} [(GeV/c)^{-1}]");
        closure->SetTitle("Other spectrum as pseudodata;pair p_{T} [GeV/c];Unfolded / truth");
        closureBBB->SetTitle("Other spectrum as pseudodata;pair p_{T} [GeV/c];Bin-by-bin / truth");
        refold->SetTitle("Refolded spectrum;pair p_{T} [GeV/c];Pairs per bin");
        input->SetTitle(Form("%s, refolding check;pair p_{T} [GeV/c];Pairs per bin",label));
        TFile out(folder+"unfolding"+suffix+".root","RECREATE");
        if(bestB) src->Get<TParameter<double>>("slopeB")->Write("best_b");
        TParameter<int>("applyFeedIn",1).Write(); TParameter<int>("nIter",nIter).Write();
        TParameter<double>("input_cov12",off).Write();
        // Distinct internal names prevent ROOT from returning a cached bin-by-bin histogram for the unfolded key.
        TH1D rawCopy(*raw), binCopy(*bin), densityCopy(*density);
        rawCopy.SetName("raw_pt"); binCopy.SetName("bbb_corrected_pt"); densityCopy.SetName("bbb_dN_dpt");
        rawCopy.Write(); binCopy.Write(); densityCopy.Write();
        for(auto h : {corr,dn,ratio,refold,input,keep,swap,swapDN,closure,closureBBB,scan[1],scan[2],rel[1],rel[2]}) h->Write();
        covH->Write(); corH->Write(); out.Close();
        gROOT->cd();
        // Plot independent copies of the two selected spectra.
        diag.cd(2*m+1); gPad->SetLeftMargin(.14);
        input->SetMarkerStyle(20); input->SetMinimum(0); input->SetMaximum(16);
        input->SetLineColor(kBlack); input->Draw("E");
        refold->SetMarkerStyle(24); refold->SetMarkerColor(kRed+1);
        refold->SetLineColor(kRed+1); refold->SetLineWidth(2); refold->Draw("HIST SAME"); refold->Draw("P SAME");
        auto ld=new TLegend(.18,.69,.76,.89);
        ld->SetBorderSize(0); ld->SetFillStyle(0);
        ld->AddEntry(input,"Data (feed-in corrected)","pe");
        ld->AddEntry(refold,Form("Refolded, iteration %d",nIter),"lp"); ld->Draw();
        diag.cd(2*m+2); gPad->SetLeftMargin(.14);
        gPad->DrawFrame(.5,20,10.5,75,Form("%s, statistical errors;Number of iterations;Relative error [%%]",label));
        auto le=new TLegend(.18,.70,.80,.87);
        le->SetBorderSize(0); le->SetFillStyle(0);
        for(int b=1;b<=nb;b++) {
            rel[b]->SetLineColor(b==1?kBlack:kBlue+1); rel[b]->SetMarkerColor(rel[b]->GetLineColor());
            rel[b]->SetLineWidth(2); rel[b]->SetMarkerStyle(19+b); rel[b]->Draw("LP SAME");
            le->AddEntry(rel[b],rel[b]->GetTitle(),"lp");
        }
        le->Draw();
        auto line=new TLine(nIter,20,nIter,61); line->SetLineStyle(2); line->SetLineColor(kRed+1); line->Draw();
    }
    fclose(log);
    diag.Print(folder+"unfolding_diagnostics"+suffixB+".pdf"); diag.Print(folder+"unfolding_diagnostics"+suffixB+".png");
}
