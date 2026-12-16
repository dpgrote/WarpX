/* Copyright 2026 The WarpX Community
 * License: BSD-3-Clause-LBNL
 */
#include "../pyWarpX.H"

#include <Particles/Collision/BinaryCollision/ParticleShufflers.H>

#include <AMReX.H>
#include <AMReX_GpuContainers.H>

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
    using Integers = std::vector<int>;

    template <typename Shuffle>
    py::array_t<int> shuffle_copy (Integers const& indices, Integers const& offsets, Shuffle shuffle)
    {
        if (!amrex::Initialized()) {
            throw std::runtime_error("Initialize AMReX before calling a particle shuffler");
        }
        if (indices.size() > std::numeric_limits<int>::max() || offsets.empty() ||
            offsets.size()-1 > std::numeric_limits<int>::max() || offsets.front() != 0 ||
            offsets.back() != static_cast<int>(indices.size()) || !std::is_sorted(offsets.begin(), offsets.end())) {
            throw py::value_error("cell_offsets must be nondecreasing, start at 0, and end at len(indices), with 32-bit counts");
        }
        py::array_t<int> result(indices.size());
        if (!indices.empty()) {
            amrex::Gpu::DeviceVector<int> slots(indices.size()), cells(offsets.size());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, indices.begin(), indices.end(), slots.begin());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, offsets.begin(), offsets.end(), cells.begin());
            shuffle(static_cast<int>(offsets.size()-1), static_cast<int>(indices.size()), cells.data(), slots.data());
            amrex::Gpu::copy(amrex::Gpu::deviceToHost, slots.begin(), slots.end(), result.mutable_data());
        }
        return result;
    }
}

void init_ParticleShufflers (py::module& m)
{
    m.def("fisher_yates_shuffle", [](Integers const& indices, Integers const& cell_offsets) {
        return shuffle_copy(indices, cell_offsets, [](int cells, int, int const* offsets, int* slots) {
            FisherYatesShuffle(cells, offsets, slots);
        });
    }, py::arg("indices"), py::arg("cell_offsets"),
    "Return a Fisher-Yates shuffled copy of integer indices within each cell. Pass cumulative offsets including the end.");

    m.def("modulus_shuffle", [](Integers const& indices, Integers const& cell_offsets, int rounds) {
        if (rounds < 1) { throw py::value_error("rounds must be positive"); }
        return shuffle_copy(indices, cell_offsets, [rounds](int cells, int np, int const* offsets, int* slots) {
            ModulusShuffle(cells, np, rounds, offsets, slots);
        });
    }, py::arg("indices"), py::arg("cell_offsets"), py::arg("rounds") = 5,
    "Return a modulus-shuffled copy of integer indices within each cell. Pass cumulative offsets including the end.");

#ifdef WARPX_USE_RANDOM123
    m.def("swap_or_not_shuffle", [](Integers const& indices, Integers const& cell_offsets, int rounds) {
        if (rounds < 1) { throw py::value_error("rounds must be positive"); }
        return shuffle_copy(indices, cell_offsets, [rounds](int cells, int np, int const* offsets, int* slots) {
            SwapOrNotShuffle(cells, np, rounds, offsets, slots);
        });
    }, py::arg("indices"), py::arg("cell_offsets"), py::arg("rounds") = 8,
    "Return a swap-or-not shuffled copy using a fixed number of rounds per cell. Pass cumulative offsets including the end.");
#endif
}
