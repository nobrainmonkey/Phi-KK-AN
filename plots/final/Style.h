// Common look of the publication figures. One canvas pixel is 0.1 mm in print:
// 860 pixels are one column (86 mm), 1780 pixels the full page width. Text of size 30 is 2 mm high.
#ifndef FINAL_STYLE_H
#define FINAL_STYLE_H
#include "TCanvas.h"
#include "TColor.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TParameter.h"
#include "TPolyMarker.h"
#include "TROOT.h"
#include "TStyle.h"

int blue, orange, red, grey;                     // coherent phi, incoherent phi, J/psi, reference
int lightBlue, lightOrange, lightRed, lightGrey; // filled areas; lightGrey: systematic boxes

// Canvas, size in pixels. Call it first, it also sets the style and the colours
TCanvas *newCanvas(int width, int height)
{
    gROOT->SetBatch();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetEndErrorSize(0);
    gStyle->SetLineWidth(2);
    gStyle->SetLabelFont(43, "xy"); // font 43: Helvetica, size in pixels
    gStyle->SetLabelSize(31, "xy");
    gStyle->SetTitleFont(43, "xy");
    gStyle->SetTitleSize(35, "xy");
    gStyle->SetTitleOffset(1.52, "x");
    gStyle->SetLegendFont(43);
    gStyle->SetLegendBorderSize(0);
    gStyle->SetLegendFillColor(0);
    gStyle->SetPaperSize(width / 100., height / 100.); // cm
    gStyle->SetLineScalePS(1);
    blue = TColor::GetColor("#1B4F8A");
    orange = TColor::GetColor("#C4720E");
    red = TColor::GetColor("#C0401F");
    grey = TColor::GetColor("#6E6E6E");
    lightBlue = TColor::GetColor("#CCDDF3");
    lightOrange = TColor::GetColor("#F8DFBF");
    lightRed = TColor::GetColor("#F9D6CB");
    lightGrey = TColor::GetColor("#CFCFCF");
    TCanvas *c = new TCanvas("c", "", width, height);
    c->SetCanvasSize(width, height);
    return c;
}

// Pad with the corners of its frame at (x1, y1) and (x2, y2), in fractions of the canvas.
// Every pad covers the whole canvas, so that text and ticks have the same size in all panels
void newPad(double x1, double y1, double x2, double y2)
{
    gPad->GetCanvas()->cd();
    TPad *pad = new TPad("pad", "", 0, 0, 1, 1);
    pad->SetMargin(x1, 1 - x2, y1, 1 - y2);
    pad->SetFillStyle(0);
    pad->SetFrameFillStyle(0);
    pad->SetFrameLineWidth(2);
    pad->SetTicks(1, 1);
    pad->Draw();
    pad->cd();
}

// DrawFrame with centred titles, ticks of 1.6 mm and numbers 1 mm from the axis
TH1F *newFrame(double xmin, double ymin, double xmax, double ymax, const char *titles, double yTitleOffset)
{
    TH1F *frame = gPad->DrawFrame(xmin, ymin, xmax, ymax, titles);
    double width = gPad->GetWw(), height = gPad->GetWh();
    frame->SetLabelOffset(9 / height, "x");
    frame->SetLabelOffset(11 / width, "y");
    frame->SetTickLength(16 / height / (1 - gPad->GetLeftMargin() - gPad->GetRightMargin()), "x");
    frame->SetTickLength(16 / width / (1 - gPad->GetTopMargin() - gPad->GetBottomMargin()), "y");
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
    frame->SetTitleOffset(yTitleOffset, "y");
    return frame;
}

void drawLine(TGraph *g, int color, int width, int style = 1)
{
    g->SetLineColor(color);
    g->SetLineWidth(width);
    g->SetLineStyle(style);
    g->SetBit(TGraph::kClipFrame); // nothing outside the frame
    g->Draw("LX");
}

// The same models appear in Figs. 2 and 3(b). Only the Sartre line width
// changes with the neutron selection in Fig. 3(b).
void drawSartreFluctuating(TGraph *g, int width = 4) { drawLine(g, blue, width); }
void drawSTARlight(TGraph *g) { drawLine(g, orange, 4, 7); }
void drawMVMDGGM(TGraph *g) { drawLine(g, TColor::GetColor("#834A95"), 4, 4); }

// Colour between a curve and the bottom of the frame
void fillBelow(TGraph *g, int color, double bottom)
{
    TGraph *area = new TGraph();
    for (int i = 0; i < g->GetN(); i++) area->SetPoint(i, g->GetPointX(i), TMath::Max(g->GetPointY(i), bottom));
    area->SetPoint(area->GetN(), g->GetPointX(g->GetN() - 1), bottom);
    area->SetPoint(area->GetN(), g->GetPointX(0), bottom);
    area->SetFillColor(color);
    area->SetBit(TGraph::kClipFrame);
    area->Draw("F");
}

// Colour between the error bars of a graph: a band
void drawBand(TGraph *g, int color, double opacity = 1)
{
    g->SetFillColorAlpha(color, opacity);
    g->SetBit(TGraph::kClipFrame);
    g->Draw("3");
}

// Systematic uncertainties
void drawBoxes(TGraph *g)
{
    g->SetFillColor(lightGrey);
    g->Draw("2");
}

// Points with error bars. Open markers (24 circle, 25 square, 26 triangle) are white inside
void drawPoints(TGraph *g, int marker, double size, int color)
{
    g->SetMarkerStyle(marker);
    g->SetMarkerSize(size);
    g->SetMarkerColor(color);
    g->SetLineColor(color);
    g->SetLineWidth(3);
    TGraph *bars = (TGraph *)g->Clone();
    bars->SetMarkerSize(0); // no gap between bar and marker
    bars->Draw("PZ");
    if (marker >= 24 && marker <= 26)
    {
        TGraph *inside = (TGraph *)g->Clone();
        inside->SetMarkerStyle(marker - 4);
        inside->SetMarkerColor(kWhite);
        inside->Draw("PX");
        g->SetMarkerStyle(marker + 47); // the same marker with a thicker line
    }
    g->Draw("PX");
}

// Pictures of nucleons (power 2) or nuclei (power 4) at n places: density exp(-(r / size)^power), size in marker units.
// Drawn as full circles, from the largest and lightest to the smallest and darkest
void drawBlobs(int n, double *x, double *y, double size, double power, int color)
{
    float r, g, b;
    gROOT->GetColor(color)->GetRGB(r, g, b);
    for (int i = 1; i < 100; i++)
    {
        double density = i / 100.;
        TPolyMarker *circles = new TPolyMarker(n, x, y);
        circles->SetMarkerStyle(20);
        circles->SetMarkerSize(2 * size * pow(-log(density), 1 / power));
        circles->SetMarkerColor(TColor::GetColor(float(1 - density * (1 - r)), float(1 - density * (1 - g)), float(1 - density * (1 - b))));
        circles->Draw();
    }
}

// A number saved as TParameter
double number(TFile *file, const char *name) { return ((TParameter<double> *)file->Get(name))->GetVal(); }
#endif
