// Master cuts of the INCOHERENT phi -> K+ K- analysis, and their variations.
//
// Every step macro takes the name of a variation and starts with
//
//     setCuts(variation);
//
// "nominal" keeps the values written below. Any other name changes ONE of them (see setCuts at
// the end of this file), and the whole chain is then run with that value: data skim, yields,
// event weights, efficiencies and cross section all read the same numbers from here.
//
// To add a systematic variation:
//     1. add one "else if" block to setCuts;
//     2. run   ./run.sh <name>      -> everything goes to output/<name>/.
#ifndef CUTS_H
#define CUTS_H
#include "TString.h"
#include <cstdio>
#include <cstdlib>

// -----------------------------------------------------------------------------------------
// Sample
// -----------------------------------------------------------------------------------------
const char *sampleName = "incoherent";
const int mcSample = 1; // MC sample set: 1 = generated pair pT 0 - 1 GeV/c

// -----------------------------------------------------------------------------------------
// Constants (not cuts)
// -----------------------------------------------------------------------------------------
const double kaonMass = 0.493677;     // GeV/c^2
const double phiWidth = 0.004249;     // GeV/c^2, PDG width of the phi
const double branchingRatio = 0.491;  // phi -> K+ K-, PDG
const double pileupVzCentre = -5;     // cm, the pileup weight is a function of |vz - pileupVzCentre|
double pileupWindowNSigma = 2;        // step 3: a pair follows the ZDC vertex if it is within this many sigma of the residual

// -----------------------------------------------------------------------------------------
// Event cuts
// -----------------------------------------------------------------------------------------
double cutVzCentre = -5;     // cm   |vz - cutVzCentre| <= cutVzHalfWidth
double cutVzHalfWidth = 45;  // cm
double cutVrMax = 5;         // cm   vr <= cutVrMax
// BBC veto of the event:
//   0  no veto (and eps_BBC = 1)
//   1  "either side": the event is rejected if BBC East OR BBC West fired
//   2  "both sides":  the event is rejected only if BBC East AND BBC West fired
// The same veto is applied to the data, to the MC and to the rho samples of the calibration
// steps, and step 8 measures the efficiency of the veto chosen here.
int cutBbcVeto = 2; // nominal of this sample: both sides
bool passBbcVeto(bool eastFired, bool westFired)
{
    if (cutBbcVeto == 1) return !eastFired && !westFired;
    if (cutBbcVeto == 2) return !(eastFired && westFired);
    return true;
}
// The same veto as a selection string for the data tuples ("P" stands for the tree prefix uls / ls).
TString bbcVetoString()
{
    if (cutBbcVeto == 1) return "P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0";
    if (cutBbcVeto == 2) return "!(P_pair_BBC_Veto_East!=0&&P_pair_BBC_Veto_West!=0)";
    return "1";
}
const char *bbcVetoName()
{
    if (cutBbcVeto == 1) return "either side";
    if (cutBbcVeto == 2) return "both sides";
    return "none";
}
bool cutRequireNPrim2 = true;  // exactly 2 primary tracks in the event, summed over all its vertices.
                               // If false: not required in data and MC, and f_Nprim = 1.
                               // The pileup weight is taken to be independent of this cut.
// Always applied (preselection of the data tuple): the pair vertex itself has exactly 2 primary tracks.

// -----------------------------------------------------------------------------------------
// Track cuts
// -----------------------------------------------------------------------------------------
int cutNHitsMin = 20; // data: nhits >= cutNHitsMin.  MC: getNhitsFit() >= cutNHitsMin + 1 (it counts the vertex)

// -----------------------------------------------------------------------------------------
// Pair cuts
// -----------------------------------------------------------------------------------------
double cutPairYMax = 0.5;     // |pair y| < cutPairYMax
double cutPairPtMin = 0.3;    // GeV/c, cutPairPtMin < pair pT < cutPairPtMax
double cutPairPtMax = 0.9;    // GeV/c
double cutChi2KKMax = 10;     // chi2_KK <= cutChi2KKMax, chi2_KK = sum of (nSigmaKaon - shift(p))^2 of the two tracks
double cutChi2PiPiMin = 15;   // chi2_pipi >= cutChi2PiPiMin (pion rejection), chi2_pipi = sum of nSigmaPion^2

// -----------------------------------------------------------------------------------------
// Mass spectrum
// -----------------------------------------------------------------------------------------
double cutMassWindowLow = 1.00;   // GeV/c^2, phi mass window
double cutMassWindowHigh = 1.04;  // GeV/c^2
const double fitMassMin = 2 * kaonMass; // GeV/c^2, lower end of the mass fit (threshold)
double fitMassMax = 1.2;          // GeV/c^2, upper end of the mass fit (the data tuple ends at 1.2)
int nMassBins = 140;              // bins of the mass spectrum between fitMassMin and fitMassMax
// Background shape that gives the nominal sideband ratio R and the nominal bin fits:
//     0: q^a e^{-bq}    1: sqrt(q) (1 + a q)    2: q^a    3: B0 (1 + a q)        q = M - 2 m_K
int backgroundShape = 0;
// Generated rapidity shape of the MC (the rapidity weight of the bin-by-bin efficiency):
//   0  flat in y, as generated (nominal)
//   1  1 + a y^2, with a fitted to dsigma/dy of the NOMINAL run of this folder
int yShapeChoice = 0;

// Signal shape of the mass fits (steps 5 and 6):
//   0  Voigtian: Breit-Wigner of the PDG width convolved with a Gaussian of free width (nominal)
//   1  the reconstructed mass distribution of the simulation (rc_mass of the MC efficiency step of the
//      NOMINAL run), with a free shift of the peak position and nothing else
int signalShape = 0;

// Generated pT shape of the MC, pT exp(-b pT^2) (the pT weight of the efficiency and response steps).
// The slope b is fitted to the phi data in step 15:
//    0  the best slope (nominal)
//   -1  its lower bound, +1 its upper bound (chi2 = minimum + 1 of the scan)
int ptShapeChoice = 0;

// The shape sqrt(q) (1 + a q) (shape 1, variation "bkg_sqrtlinear") IS a valid alternative for the
// incoherent sample: the kaons near threshold are reconstructed here, the free exponent of the
// nominal shape comes out at a = 0.56 (68% range 0.28 to 1.07), and the sqrt(q) fit is as good
// as the nominal one (chi2 118.7/135 against 118.7/134). It is excluded for coherent only.
const bool useSqrtTurnOnShape = true;

// -----------------------------------------------------------------------------------------
// Methods (choices, not cuts). Every method is always computed and saved; these two switches
// only choose which one is written as THE result (dsigma_dy, dsigma_dpt, dsigma_dpt2).
// -----------------------------------------------------------------------------------------
// Yield of a 1-D bin:
//     0: projection of the 2-D (y, pT) cells, background subtracted with the sideband ratio R (nominal)
//     1: mass fit in the 1-D bin
int yieldMethod = 0;
// Correction for efficiency and bin migration:
//     0: bin by bin, rc/mc (nominal for the INCOHERENT sample)
//     1: unfolding (iterative, D'Agostini, 3 iterations)
// Incoherent: the bins are wide compared with the resolution (87 to 99% of the selected pairs are
// reconstructed in the bin they were generated in), so there is no migration to unfold and the
// bin-by-bin correction is kept. The unfolding and the 2-D bin by bin are cross-checks.
int correctionMethod = 0;

// -----------------------------------------------------------------------------------------
// Analysis bins (the same in data and MC)
// -----------------------------------------------------------------------------------------
const int nPtBins = 7;
double ptEdges[nPtBins + 1] = {0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9}; // GeV/c
const int nYBins = 5;
double yEdges[nYBins + 1] = {-0.5, -0.3, -0.1, 0.1, 0.3, 0.5};

// -----------------------------------------------------------------------------------------
// Variations
// -----------------------------------------------------------------------------------------
void setCuts(TString variation)
{
    if (variation == "nominal")
    {
        // nothing changes
    }
    // ----- event selection -----
    else if (variation == "no_nprim2") cutRequireNPrim2 = false;
    else if (variation == "no_bbc_veto") cutBbcVeto = 0;
    else if (variation == "bbc_either_side") cutBbcVeto = 1;
    else if (variation == "bbc_both_sides") cutBbcVeto = 2;
    // ----- pileup weight: the matching window of its method (step 3) -----
    else if (variation == "pileup_window15") pileupWindowNSigma = 1.5;
    else if (variation == "pileup_window25") pileupWindowNSigma = 2.5;
    // ----- methods -----
    else if (variation == "yield_binfit") yieldMethod = 1;
    else if (variation == "unfolding") correctionMethod = 1;
    else if (variation == "binbybin") correctionMethod = 0;
    else if (variation == "yield_binfit_unfolding")
    {
        yieldMethod = 1;
        correctionMethod = 1;
    }
    // ----- vertex and track -----
    else if (variation == "vz35") cutVzHalfWidth = 35;   // |vz + 5| <= 35 cm
    else if (variation == "vz100")                       // |vz| <= 100 cm
    {
        cutVzCentre = 0;
        cutVzHalfWidth = 100;
    }
    else if (variation == "vr3") cutVrMax = 3;
    else if (variation == "nhits15") cutNHitsMin = 15;
    else if (variation == "nhits25") cutNHitsMin = 25;
    // ----- PID -----
    else if (variation == "chi2kk8") cutChi2KKMax = 8;
    else if (variation == "chi2kk15") cutChi2KKMax = 15;
    else if (variation == "chi2pipi10") cutChi2PiPiMin = 10;
    else if (variation == "chi2pipi20") cutChi2PiPiMin = 20;
    // ----- mass window, fit range, background shape -----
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
    // ----- generated rapidity shape of the MC -----
    else if (variation == "yshape_data") yShapeChoice = 1;
    // ----- signal shape of the mass fits -----
    else if (variation == "signal_template") signalShape = 1;
    // ----- generated pT shape of the MC -----
    else if (variation == "ptshape_low") ptShapeChoice = -1;
    else if (variation == "ptshape_high") ptShapeChoice = 1;
    else
    {
        printf("cuts.h: unknown variation \"%s\"\n", variation.Data());
        exit(1);
    }

    printf("---------------------------------------------------------------\n");
    printf("%s, variation \"%s\"\n", sampleName, variation.Data());
    printf("  |vz - (%g)| <= %g cm, vr <= %g cm, nhits >= %d\n", cutVzCentre, cutVzHalfWidth, cutVrMax, cutNHitsMin);
    printf("  BBC veto: %s, exactly 2 primary tracks in the event: %s\n", bbcVetoName(), cutRequireNPrim2 ? "yes" : "NO");
    printf("  |pair y| < %g, %g < pair pT < %g GeV/c, chi2_KK <= %g, chi2_pipi >= %g\n", cutPairYMax, cutPairPtMin, cutPairPtMax, cutChi2KKMax,
           cutChi2PiPiMin);
    printf("  mass window %g - %g, fit range %g - %g GeV/c^2 in %d bins, background shape %d\n", cutMassWindowLow,
           cutMassWindowHigh, fitMassMin, fitMassMax, nMassBins, backgroundShape);
    printf("  yield: %s; correction: %s\n", yieldMethod == 0 ? "2-D sideband ratio R" : "1-D bin fits",
           correctionMethod == 0 ? "bin by bin" : "unfolding");
    printf("---------------------------------------------------------------\n");
}

#endif
