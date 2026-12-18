#pragma once

#include "BP.h"

namespace p3 {

using BPVector = vectors<matrix_index,BP>;

// Apply the counit on each target summand. Output indices name cogenerators.
BPVector bp_project(const BPVector& raw, const FreeBPCoMod& target);

void bp_check_raw_row(const BPVector& row, const FreeBPCoMod& target,
                      int internal_degree, const BP_Op& bp);

// Expand a BP_*BP coefficient, given in right-unit notation, in one summand.
BPVector bp_expand_cogenerator(const BPBP& value, const FreeBPCoMod& target,
                               matrix_index cogenerator, int internal_degree,
                               BP_Op& bp);

// Projections are indexed by raw source position and valued in target
// cogenerator coordinates. Evaluate only when degree(source)+shift fits.
BPVector bp_adjoint_row(const std::vector<BPVector>& projections,
                        const FreeBPCoMod& source, const FreeBPCoMod& target,
                        matrix_index position, int shift, BP_Op& bp);

} // namespace p3
