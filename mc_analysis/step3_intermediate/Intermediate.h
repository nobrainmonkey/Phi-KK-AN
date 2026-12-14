#pragma once
#include "TString.h"
#include <cmath>
#include <stdexcept>

// Intermediate MC only. The data chain has its own matching edges in results/intermediate/cuts.h.
// Bins are (low,high]. All corrections act on pair pT in GeV/c.
namespace Intermediate {
    constexpr int iterations = 1;
    // Mode 2, as in results/intermediate: allow a single fired side.
    inline bool passBbcVeto(bool east, bool west) { return !(east && west); }
    inline double splitPt(const TString &variation)
    {
        if (variation == "nominal") return 0.20;
        if (variation == "equal_pt2") return std::sqrt(0.05);
        throw std::invalid_argument("Choose nominal or equal_pt2");
    }
}
