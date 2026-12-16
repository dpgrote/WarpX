/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#ifndef WARPX_SWAP_OR_NOT_SHUFFLE_H_
#define WARPX_SWAP_OR_NOT_SHUFFLE_H_

#include <AMReX_Algorithm.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Random.H>

// Random123 recognizes nvcc, but treats HIP device compilation as ordinary Clang.
#if defined(__HIP_DEVICE_COMPILE__) && __HIP_DEVICE_COMPILE__
#   define R123_CUDA_DEVICE __device__
#   define R123_THROW(x) __builtin_trap()
#endif
#include <Random123/philox.h>

#include <cstddef>
#include <cstdint>
#include <limits>

template <typename T_index>
void SwapOrNotShuffle (int n_cells, T_index np, int rounds, T_index const* cell_offsets, T_index* indices)
{
    static_assert(sizeof(T_index) <= sizeof(std::uint32_t)); // DenseBins slot indices
    if (np <= 1) { return; }
    using Philox = r123::Philox4x32_R<10>;
    auto const stride = static_cast<std::size_t>(rounds);
    amrex::Gpu::AsyncVector<Philox::key_type> keys(n_cells);
    amrex::Gpu::AsyncVector<T_index> pivots(n_cells * stride);
    amrex::Gpu::AsyncVector<T_index> original(np);
    auto* key = keys.data();
    auto* pivot = pivots.data();
    auto* src = original.data();

    amrex::ParallelForRNG(n_cells, [=] AMREX_GPU_DEVICE (int cell, amrex::RandomEngine const& engine) noexcept {
        auto const n = cell_offsets[cell+1] - cell_offsets[cell];
        if (n <= 1) { return; }
        constexpr auto bound = std::numeric_limits<std::uint32_t>::max();
        key[cell] = {{amrex::Random_int(bound, engine), amrex::Random_int(bound, engine)}};
        for (int r = 0; r < rounds; ++r) {
            pivot[cell * stride + r] = amrex::Random_int(n, engine);
        }
    });
    amrex::Gpu::copyAsync(amrex::Gpu::deviceToDevice, indices, indices + np, src);
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (T_index ip) noexcept {
        int const cell = amrex::bisect(cell_offsets, 0, n_cells, ip);
        auto const start = cell_offsets[cell];
        auto const n = cell_offsets[cell+1] - start;
        if (n <= 1) { return; }
        auto x = ip - start;
        auto const cell_key = key[cell];
        // Each round is its own inverse. Trace the output slot back to its source.
        for (int r = rounds; r-- > 0;) {
            auto const k = pivot[cell * stride + r];
            auto const y = k >= x ? k - x : n - (x - k);
            // Both endpoints of this pair must make the same swap decision.
            Philox::ctr_type const ctr = {{static_cast<std::uint32_t>(amrex::min(x, y)),
                                           static_cast<std::uint32_t>(r), 0u, 0u}};
            if (Philox{}(ctr, cell_key)[0] & 1u) { x = y; }
        }
        indices[ip] = src[start + x];
    });
}
#endif
