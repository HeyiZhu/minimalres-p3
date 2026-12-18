#pragma once

#include "BP.h"
#include "matrices_mem.h"
#include <cstddef>
#include <vector>

namespace p3 {

using BPVector = vectors<matrix_index,BP>;

// Solve P(injection(x)) = prescribed(x) for every supplied row x. P is
// indexed by raw source positions, with zero on columns that are not pivots.
// The caller supplies only the homogeneous rows in the working degree range.
std::vector<BPVector> bp_prescribed_projection(const matrix_mem<BP>& injection,
                                             const std::vector<BPVector>& prescribed,
                                             std::size_t raw_rank, BP_Op& bp);

} // namespace p3
