// plots/NoteStyle.h
//
// ONE STYLE for the figures of the analysis note. It reproduces the look of plots/events/PlotStyle.h
// (which the event, track and candidate figures already use) with plain functions, for macros that
// draw their own frames, fits, graphs and 2-D histograms.
// The final result plots of results/combined/ keep their own style and do not use this header.
//
// How a macro uses it:
//     #include "../NoteStyle.h"                       (path relative to the macro)
//     setNoteStyle();                                 first line of the macro
//     TCanvas *c = noteCanvas("c_name");              one panel, 1100 x 800
//     TH1F *frame = noteFrame(c, xLow, yLow, xHigh, yHigh, "x title", "y title");
//     noteHist(h, 0, true);  h->Draw("E1 SAME");      colour 0, points with error bars
//     noteLabel("ZDCMB, BBC veto", "second line");    the block at the top left
//     TLegend *legend = noteLegend(0.55, 0.75, 0.93, 0.925);
//     c->Print("name.pdf");
//
// Rules for a note figure:
//   - one panel per PDF file; panels are put side by side in the note, not in ROOT
//   - no recipe or long title on the plot: at most the label block and a short legend.
//     How the plot is made belongs in the header comment of the macro and in the caption.
//   - colours only from noteColor(), with the convention written there: data are black filled
//     circles, the fit or model is a red curve, a second data set is blue with open circles.
//     Different data sets differ in marker shape as well as in colour.
//   - no "Entries = ..." in legends, no bold text, no coloured text
#ifndef NOTE_STYLE_H
#define NOTE_STYLE_H
#include "TAxis.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TF1.h"
#include "TGraph.h"
#include "TH1.h"
#include "TH2.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"

// Sizes and positions, the same numbers as PlotStyle.h
const int noteCanvasWidth = 1100;
const int noteCanvasHeight = 800;
const double noteMarginLeft = 0.14;
const double noteMarginRight = 0.045;
const double noteMarginRight2D = 0.15; // room for the colour palette
const double noteMarginBottom = 0.13;
const double noteMarginTop = 0.055;
const double noteLabelSize = 0.040;  // axis numbers
const double noteTitleSize = 0.047;  // axis titles
const double noteTextSize = 0.036;   // label block and free text
const double noteLegendSize = 0.033; // legend entries
const double noteLabelX = 0.18;      // top-left corner of the label block (NDC)
const double noteLabelY = 0.915;
const char *noteLine1 = "Au+Au, Run 19";
const char *noteLine2 = "#sqrt{s_{NN}} = 200 GeV";

// Colours, in the order they are to be used (the same six as plots/events/PlotStyle.h):
// 0 black, 1 red, 2 blue, 3 green, 4 orange, 5 grey
// Convention: data points are black filled circles (0); a fit or model curve is red (1); a second
// data set or curve is blue (2); grey (5) is for reference lines, bands and things in the background.
int noteColor(int index)
{
    const char *colors[6] = {"#000000", "#C1272D", "#0057A8", "#1B7837", "#D9730D", "#6E6E6E"};
    return TColor::GetColor(colors[index % 6]);
}
// Line styles in the order they are to be used with the colours: solid, dashed, long dashed, dash-dotted, dotted
int noteLineStyle(int index)
{
    const int styles[6] = {1, 2, 7, 9, 3, 5};
    return styles[index % 6];
}
// Marker styles in the order they are to be used with the colours:
// filled circle, open circle, filled square, open square, filled triangle, open triangle
int noteMarkerStyle(int index)
{
    const int styles[6] = {20, 24, 21, 25, 22, 26};
    return styles[index % 6];
}
const double noteMarkerSize = 1.3; // large enough that the marker, not the error bar, is what the eye sees
const int noteLineWidth = 2;       // histogram lines and error bars
const int noteCurveWidth = 3;      // fitted and model curves

// Global style: fonts, sizes, margins, ticks. Call it first in every macro.
void setNoteStyle()
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetOptFit(0);
    gStyle->SetCanvasColor(kWhite);
    gStyle->SetCanvasBorderMode(0);
    gStyle->SetPadColor(kWhite);
    gStyle->SetPadBorderMode(0);
    gStyle->SetFrameFillColor(kWhite);
    gStyle->SetFrameBorderMode(0);
    gStyle->SetFrameLineWidth(1);
    gStyle->SetPadLeftMargin(noteMarginLeft);
    gStyle->SetPadRightMargin(noteMarginRight);
    gStyle->SetPadBottomMargin(noteMarginBottom);
    gStyle->SetPadTopMargin(noteMarginTop);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    gStyle->SetTextFont(42);
    gStyle->SetLabelFont(42, "XYZ");
    gStyle->SetTitleFont(42, "XYZ");
    gStyle->SetLabelSize(noteLabelSize, "XYZ");
    gStyle->SetTitleSize(noteTitleSize, "XYZ");
    gStyle->SetLabelOffset(0.008, "XYZ");
    gStyle->SetTickLength(0.025, "XYZ");
    gStyle->SetNdivisions(505, "XYZ");
    gStyle->SetTitleOffset(1.15, "X");
    gStyle->SetTitleOffset(1.40, "Y");
    gStyle->SetLegendBorderSize(0);
    gStyle->SetLegendFillColor(0);
    gStyle->SetLegendFont(42);
    gStyle->SetLegendTextSize(noteLegendSize);
    gStyle->SetHistLineWidth(noteLineWidth);
    gStyle->SetFuncWidth(noteCurveWidth);
    gStyle->SetMarkerStyle(20);
    gStyle->SetMarkerSize(noteMarkerSize);
    gStyle->SetEndErrorSize(0);
    gStyle->SetPalette(kBird);
    gStyle->SetNumberContours(99);
    gStyle->SetPaperSize(26, 19); // cm: the PDF page is the canvas, without white space around it
    gROOT->ForceStyle();
}

// Axis style of one axis (for objects made before setNoteStyle, or read from a file)
void noteAxis(TAxis *axis)
{
    axis->SetLabelFont(42);
    axis->SetTitleFont(42);
    axis->SetLabelSize(noteLabelSize);
    axis->SetTitleSize(noteTitleSize);
    axis->SetLabelOffset(0.008);
    axis->SetTickLength(0.025);
    axis->SetNdivisions(505);
    axis->SetAxisColor(kBlack);
    axis->SetLabelColor(kBlack);
    axis->SetTitleColor(kBlack);
}

// One-panel canvas. is2D: wide right margin for the palette.
TCanvas *noteCanvas(const char *name, bool is2D = false)
{
    TCanvas *canvas = new TCanvas(name, "", noteCanvasWidth, noteCanvasHeight);
    canvas->SetFillColor(kWhite);
    canvas->SetLeftMargin(noteMarginLeft);
    canvas->SetRightMargin(is2D ? noteMarginRight2D : noteMarginRight);
    canvas->SetBottomMargin(noteMarginBottom);
    canvas->SetTopMargin(noteMarginTop);
    canvas->SetTickx(1);
    canvas->SetTicky(1);
    return canvas;
}

// Empty frame with the axis style and titles. Draw everything else with "SAME".
TH1F *noteFrame(TVirtualPad *pad, double xLow, double yLow, double xHigh, double yHigh, const char *xTitle, const char *yTitle)
{
    pad->cd();
    TH1F *frame = pad->DrawFrame(xLow, yLow, xHigh, yHigh);
    frame->SetTitle("");
    frame->SetStats(false);
    noteAxis(frame->GetXaxis());
    noteAxis(frame->GetYaxis());
    frame->GetXaxis()->SetTitle(xTitle);
    frame->GetYaxis()->SetTitle(yTitle);
    frame->GetXaxis()->SetTitleOffset(1.15);
    frame->GetYaxis()->SetTitleOffset(1.40);
    return frame;
}

// Style of a 1-D histogram. points: true for markers with error bars (draw with "E1"), false for a line ("HIST").
void noteHist(TH1 *hist, int colorIndex, bool points)
{
    hist->SetTitle("");
    hist->SetStats(false);
    hist->SetFillStyle(0);
    hist->SetLineColor(noteColor(colorIndex));
    hist->SetMarkerColor(noteColor(colorIndex));
    hist->SetLineWidth(noteLineWidth);
    hist->SetLineStyle(points ? 1 : noteLineStyle(colorIndex));
    hist->SetMarkerStyle(noteMarkerStyle(colorIndex));
    hist->SetMarkerSize(noteMarkerSize);
    noteAxis(hist->GetXaxis());
    noteAxis(hist->GetYaxis());
    hist->GetXaxis()->SetTitleOffset(1.15);
    hist->GetYaxis()->SetTitleOffset(1.40);
}

// Style of a graph (points with error bars)
void noteGraph(TGraph *graph, int colorIndex)
{
    graph->SetTitle("");
    graph->SetLineColor(noteColor(colorIndex));
    graph->SetMarkerColor(noteColor(colorIndex));
    graph->SetLineWidth(noteLineWidth);
    graph->SetMarkerStyle(noteMarkerStyle(colorIndex));
    graph->SetMarkerSize(noteMarkerSize);
}

// Style of a fitted or drawn function
void noteFunction(TF1 *function, int colorIndex, int lineStyle = 1)
{
    function->SetLineColor(noteColor(colorIndex));
    function->SetLineWidth(noteCurveWidth);
    function->SetLineStyle(lineStyle);
    function->SetNpx(1000);
}

// Style of a 2-D histogram, drawn with "COLZ" on a canvas made with noteCanvas(name, true)
void noteHist2D(TH2 *hist)
{
    hist->SetTitle("");
    hist->SetStats(false);
    noteAxis(hist->GetXaxis());
    noteAxis(hist->GetYaxis());
    noteAxis(hist->GetZaxis());
    hist->GetXaxis()->SetTitleOffset(1.15);
    hist->GetYaxis()->SetTitleOffset(1.40);
}

// The label block at the top left: "Run-19 Au+Au" (bold), "sqrt(s_NN) = 200 GeV", then up to four more lines
// (trigger and the selection that defines the plot). Returns the y (NDC) below the last line.
// x, y: the top-left corner; the defaults are the standard position.
double noteLabel(const char *line3 = "", const char *line4 = "", const char *line5 = "", const char *line6 = "", double x = noteLabelX, double y = noteLabelY)
{
    TLatex text;
    text.SetNDC();
    text.SetTextAlign(13);
    text.SetTextColor(kBlack);
    text.SetTextFont(42); // regular weight: no bold line on the plots
    text.SetTextSize(noteTextSize);
    text.DrawLatex(x, y, noteLine1);
    y -= 0.050;
    text.DrawLatex(x, y, noteLine2);
    y -= 0.050;
    const char *lines[4] = {line3, line4, line5, line6};
    for (int i = 0; i < 4; i++)
    {
        if (TString(lines[i]) == "") continue;
        text.DrawLatex(x, y, lines[i]);
        y -= 0.050;
    }
    return y;
}

// One line of free text in NDC, in the text size of the label block. align: 13 left/top, 33 right/top.
void noteText(double x, double y, const char *line, int align = 13, double size = noteTextSize)
{
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(size);
    text.SetTextAlign(align);
    text.DrawLatex(x, y, line);
}

// Legend without border. The standard place is the top right: noteLegend(0.55, 0.925 - 0.051 * nEntries, 0.93, 0.925)
TLegend *noteLegend(double x1, double y1, double x2, double y2)
{
    TLegend *legend = new TLegend(x1, y1, x2, y2);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(noteLegendSize);
    legend->SetMargin(0.22);
    return legend;
}

// Dashed vertical line that marks a cut value or a window edge, from yLow to yHigh in axis units
TLine *noteCutLine(double x, double yLow, double yHigh)
{
    TLine *line = new TLine(x, yLow, x, yHigh);
    line->SetLineColor(noteColor(5));
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw();
    return line;
}
#endif
