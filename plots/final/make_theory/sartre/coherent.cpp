// Evaluate Sartre's UPC cross section in one range of pair pT. The FFT already
// includes both photon directions. Integrate over |y| < 0.5 only once.
#include "CrossSection.h"
#include "EventGeneratorSettings.h"
#include "Kinematics.h"
#include "TableCollection.h"
#include <TGraph.h>
#include <TH1.h>
#include <TROOT.h>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;

// Called in the final B sum, after interference. Mode 2 includes hadronic
// survival. B and the photonuclear grid are fixed for the lifetime of this run.
double mutualExcitation(size_t index, double bx, double by, double hc)
{
    static TGraph probability("../breakup_mode2.txt");
    static vector<double> weights(512 * (512 / 2 + 1), -1.);
    double &weight = weights.at(index);
    if (weight < 0)
    {
        const double b = hc * hypot(bx, by);
        if (!probability.GetN() || b > probability.GetPointX(probability.GetN() - 1))
            throw runtime_error("Missing XnXn probability");
        weight = b < probability.GetPointX(0) ? 0 : probability.Eval(b);
        if (!(weight >= 0 && weight <= 1)) throw runtime_error("Invalid XnXn probability");
    }
    return weight;
}

int main(int argc, char **argv)
{
    if (argc != 4) return 1;
    const int start = stoi(argv[1]), end = stoi(argv[2]), ny = stoi(argv[3]);
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    setenv("SARTRE_DIR", filesystem::absolute("tables_hot").c_str(), 1);
    auto card = EventGeneratorSettings::instance();
    if (!card->readSettingsFromFile("tables_hot/card") || !card->UPC() || !card->hasSubstructure())
        throw runtime_error("Missing or incorrect UPC card");
    TableCollection gold, proton;
    for (auto table : {&gold, &proton})
    {
        if (!table->init(table == &gold ? 197 : 1, card->dipoleModelType(), card->dipoleModelParameterSet(), 333))
            throw runtime_error("Missing amplitude tables");
        table->setHasSubstructure(table == &gold);
    }
    CrossSection sartre(&gold, &proton);
    const double mass = card->lookupPDG(333)->Mass();
    const double energy = sqrt(Kinematics::s(card->eBeam(), card->hBeam()));
    if (abs(energy - 200) > 1e-4) throw runtime_error("Unexpected beam energy");

    for (int i = start; i < end; ++i)
    {
        const double pt = (i + .5) * .0025, t = -pt * pt;
        double sum = 0;
        for (int j = 0; j < ny; ++j)
        {
            const double y = (j + .5) / ny - .5;
            const double x = sqrt(mass * mass - t) / energy * exp(-y);
            if (x < gold.minX() || x > gold.maxX() || t < gold.minT() || t > gold.maxT())
                throw runtime_error("Point outside the Sartre grid");
            if (!Kinematics::validUPC(100, 100, t, x, mass, false)) continue;
            // |dx/dy| = x. Native Sartre units are nb.
            const double mb = 1e-6 * x * sartre.dsigdtdxp_coherent(t, x, 512);
            if (!isfinite(mb) || mb < 0) throw runtime_error("Invalid coherent spectrum");
            sum += mb / ny;
        }
        cout << "coherent " << i << " " << setprecision(10) << sum << endl;
    }
}
