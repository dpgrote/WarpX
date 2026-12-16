/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#include <Particles/Collision/BinaryCollision/SwapOrNotShuffle.H>

#include <AMReX.H>
#include <AMReX_GpuContainers.H>

#include <algorithm>
#include <functional>
#include <numeric>
#include <string>
#include <vector>

namespace
{
    void check_shuffle (const std::vector<int>& counts, int rounds)
    {
        std::vector<int> offsets(counts.size() + 1, 0);
        std::partial_sum(counts.begin(), counts.end(), offsets.begin() + 1);
        const int np = offsets.back();
        // DenseBins stores particle indices, not the slots' positions in the bin.
        std::vector<int> original(np);
        std::iota(original.rbegin(), original.rend(), 0);

        amrex::Gpu::DeviceVector<int> device_offsets(offsets.size());
        amrex::Gpu::DeviceVector<int> indices(np);
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, offsets.begin(), offsets.end(), device_offsets.begin());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, original.begin(), original.end(), indices.begin());

        SwapOrNotShuffle(static_cast<int>(counts.size()), np, rounds, device_offsets.data(), indices.data());

        std::vector<int> result(np);
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, indices.begin(), indices.end(), result.begin());
        if (np > 1 && result == original) {
            amrex::Abort("SwapOrNot left the entire mixed-occupancy tile unchanged");
        }
        for (std::size_t i = 0; i < counts.size(); ++i) {
            auto first = result.begin() + offsets[i];
            auto last = result.begin() + offsets[i+1];
            // The original slice is descending, so sorting restores it exactly.
            std::sort(first, last, std::greater<int>{});
            if (!std::equal(first, last, original.begin() + offsets[i])) {
                amrex::Abort("SwapOrNot changed the membership of cell " + std::to_string(i));
            }
        }
    }
}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    check_shuffle({0, 0, 0}, 1);
    check_shuffle({1}, 8);
    for (int rounds : {1, 12}) {
        check_shuffle({0, 1, 2, 3, 0, 0, 31, 32, 33, 257, 1024, 1025, 1, 0}, rounds);
    }
    amrex::Finalize();
}
