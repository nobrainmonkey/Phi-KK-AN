// One STARlight run per process. Normalize before the decay and before any pT cut.
#include "starlight.h"
#include "inputParameters.h"
#include "randomgenerator.h"
#include <TH1D.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
    inputParameters card;
    if (!card.configureFromFile("slight.in") || !card.init() || card.impulseVM() ||
        card.prodParticleId() != 333 || card.maxRapidity() != .5 || card.inputBranchingRatio() != 1 ||
        card.interferenceEnabled() != (card.productionMode() == 2))
        throw std::runtime_error("Invalid STARlight spectrum card");
    randomGenerator random;
    random.SetSeed(card.randomSeed());
    starlight generator;
    generator.setInputParameters(&card);
    generator.setRandomGenerator(&random);
    if (!generator.init()) throw std::runtime_error("STARlight initialization failed");
    const double mb = 1000 * generator.getTotalCrossSection();
    const unsigned int n = card.nmbEvents();
    std::vector<double> edges;
    for (int i = 0; i <= 900; i += i < 160 ? 2 : 10) edges.push_back(i * .001);
    TH1D counts("counts", "Generated pairs;p_{T} (GeV/c)", edges.size() - 1, edges.data());
    for (unsigned int i = 0; i < n; ++i)
    {
        auto event = generator.produceEvent();
        const auto &pair = *event.getParticles();
        if (pair.size() != 2 || pair[0].getPdgCode() * pair[1].getPdgCode() != -321 * 321)
            throw std::runtime_error("Expected K+ K-");
        const auto &a = pair[0], &b = pair[1];
        const double y = std::atanh((a.GetPz() + b.GetPz()) / (a.GetE() + b.GetE()));
        const double pt = std::hypot(a.GetPx() + b.GetPx(), a.GetPy() + b.GetPy());
        if (!std::isfinite(y + pt)) throw std::runtime_error("Invalid pair");
        if (std::abs(y) < .5) counts.Fill(pt > 0 && pt < .9 ? std::nextafter(pt, 0.) : pt);
    }

    std::ofstream out("spectrum.txt");
    out << std::setprecision(10);
    for (int i = 1; i <= counts.GetNbinsX(); ++i)
    {
        const double low = edges[i - 1] * edges[i - 1], high = edges[i] * edges[i];
        out << low << " " << high << " " << mb * counts.GetBinContent(i) / (n * (high - low)) << "\n";
    }
    std::cout << "Mode " << card.productionMode() << ", breakup " << card.beamBreakupMode()
              << ", total " << std::setprecision(9) << mb << " mb, " << n << " generated\n";
    return out && mb > 0 && counts.GetEntries() > .99 * n ? 0 : 1;
}
