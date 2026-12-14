// Step 01 uses only the MC sample and kaon mass. The other steps call setCuts(variation).
#ifndef INTERMEDIATE_CUTS_H
#define INTERMEDIATE_CUTS_H
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <stdexcept>

const char *sampleName = "intermediate";
const int mcSample = 1; // MC sample set: 1 = generated pair pT 0 - 1 GeV/c
const double kaonMass = 0.493677;   // GeV/c^2
const double phiWidth = 0.004249;   // GeV/c^2
const double branchingRatio = 0.491; // phi -> K+ K-, as in both main samples
const double pileupVzCentre = -5;  // cm, the map is in |vz + 5|

// The phi sample covers 0.1 < pT <= 0.3 GeV/c. Use the same edges in steps 04, 05 and 06.
// The rho calibration in step 03 uses its own pT-integrated sample, 0 < pT < 0.9 GeV/c.
const double cutPairPtMin = 0.1, cutPairPtMax = 0.3, cutPairYMax = 0.5;
const int nPtBins = 2;
double ptEdges[nPtBins + 1] = {cutPairPtMin, 0.20, cutPairPtMax};
const int nYBins = 1;
const double yEdges[nYBins + 1] = {-cutPairYMax, cutPairYMax};

const double fitMassMin = 2 * kaonMass;
int nMassBins = 40;
bool useSignalTemplate = false;
int unfoldIterations = 1;
// Step 19 selects a matched step 16 efficiency and step 18 response/prior.
// The dipole variation rebuilds the primary model in steps 14 and 16-18.
int priorIndex = 0;   // 0 Combined, 1 flat, 2 scan minimum
bool useDipole = false;
const bool useSqrtTurnOnShape = true; // compare all four backgrounds

int cutBbcVeto, cutNHitsMin, backgroundShape;
int yieldMethod, correctionMethod;
bool cutRequireNPrim2;
double cutVzCentre, cutVzHalfWidth, cutVrMax, pileupWindowNSigma;
double cutChi2KKMax, cutChi2PiPiMin;
double cutMassWindowLow, cutMassWindowHigh, fitMassMax;

bool passBbcVeto(bool eastFired, bool westFired)
{
    if (cutBbcVeto == 1) return !eastFired && !westFired;
    if (cutBbcVeto == 2) return !(eastFired && westFired);
    return true;
}

const char *bbcVetoName()
{
    if (cutBbcVeto == 1) return "either side";
    if (cutBbcVeto == 2) return "both sides";
    return "none";
}

// The same veto as a selection string for the data tuples ("P" stands for the tree prefix uls / ls).
TString bbcVetoString()
{
    if (cutBbcVeto == 1) return "P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0";
    if (cutBbcVeto == 2) return "!(P_pair_BBC_Veto_East!=0&&P_pair_BBC_Veto_West!=0)";
    return "1";
}

void setCuts(TString variation)
{
    // Nominal selection. Vertex distances are in cm and masses in GeV/c^2.
    cutBbcVeto = 2; // nominal: reject East AND West. bbc_either_side is the mode 1 check.
    cutRequireNPrim2 = true;
    cutVzCentre = -5;
    cutVzHalfWidth = 45;
    cutVrMax = 5;
    cutNHitsMin = 20;
    pileupWindowNSigma = 2;
    cutChi2KKMax = 10;
    cutChi2PiPiMin = 15;
    cutMassWindowLow = 1.00;
    cutMassWindowHigh = 1.04;
    fitMassMax = 1.2;
    backgroundShape = 0; // q^a exp(-bq)
    nMassBins = 40;
    useSignalTemplate = false;
    unfoldIterations = 1;
    priorIndex = 0;
    useDipole = false;
    yieldMethod = 0;      // 0: step 05 sideband, 1: step 06 bin fits
    correctionMethod = 1; // 0: bin by bin, 1: step 18 unfolding (one iteration)
    ptEdges[1] = 0.20;

    // Each variation gets its own calibration files, skim and weights.
    if (variation == "nominal") {}
    else if (variation == "equal_pt2") ptEdges[1] = std::sqrt(0.05);
    else if (variation == "yield_binfit" || variation == "yield_binfit_unfolding") yieldMethod = 1;
    else if (variation == "binbybin") correctionMethod = 0;
    else if (variation == "unfolding") correctionMethod = 1;
    else if (variation == "ptshape_flat") priorIndex = 1;
    else if (variation == "ptshape_best_b") priorIndex = 2;
    else if (variation == "ptshape_dipole") useDipole = true;
    else if (variation == "iter2") unfoldIterations = 2;
    else if (variation == "iter3") unfoldIterations = 3;
    else if (variation == "iter4") unfoldIterations = 4;
    else if (variation == "massbins20") nMassBins = 20;
    else if (variation == "massbins30") nMassBins = 30;
    else if (variation == "signal_template") useSignalTemplate = true;
    else if (variation == "no_nprim2") cutRequireNPrim2 = false;
    else if (variation == "no_bbc_veto") cutBbcVeto = 0;
    else if (variation == "bbc_either_side") cutBbcVeto = 1;
    else if (variation == "bbc_both_sides") cutBbcVeto = 2;
    else if (variation == "pileup_window15") pileupWindowNSigma = 1.5;
    else if (variation == "pileup_window25") pileupWindowNSigma = 2.5;
    else if (variation == "vz35") cutVzHalfWidth = 35;
    else if (variation == "vz100")
    {
        cutVzCentre = 0;
        cutVzHalfWidth = 100;
    }
    else if (variation == "vr3") cutVrMax = 3;
    else if (variation == "nhits15") cutNHitsMin = 15;
    else if (variation == "nhits25") cutNHitsMin = 25;
    else if (variation == "chi2kk8") cutChi2KKMax = 8;
    else if (variation == "chi2kk15") cutChi2KKMax = 15;
    else if (variation == "chi2pipi10") cutChi2PiPiMin = 10;
    else if (variation == "chi2pipi20") cutChi2PiPiMin = 20;
    else if (variation == "mass_narrow")
    {
        cutMassWindowLow = 1.005;
        cutMassWindowHigh = 1.035;
    }
    else if (variation == "mass_wide")
    {
        cutMassWindowLow = 0.995;
        cutMassWindowHigh = 1.045;
    }
    else if (variation == "fitmax115") fitMassMax = 1.15;
    else if (variation == "fitmax110") fitMassMax = 1.10;
    else if (variation == "bkg_sqrtlinear") backgroundShape = 1;
    else if (variation == "bkg_power") backgroundShape = 2;
    else if (variation == "bkg_linear") backgroundShape = 3;
    else throw std::invalid_argument(Form("Unknown intermediate variation: %s", variation.Data()));

    printf("%s, variation %s\n", sampleName, variation.Data());
    printf("  BBC veto %d, require Nprim = 2: %s, |vz - (%g)| <= %g cm, vr <= %g cm, nhits >= %d\n",
           cutBbcVeto, cutRequireNPrim2 ? "yes" : "no", cutVzCentre, cutVzHalfWidth, cutVrMax, cutNHitsMin);
    printf("  Phi: |y| < %g, %g < pair pT <= %g GeV/c, chi2_KK <= %g, chi2_pipi >= %g\n",
           cutPairYMax, cutPairPtMin, cutPairPtMax, cutChi2KKMax, cutChi2PiPiMin);
}
#endif
