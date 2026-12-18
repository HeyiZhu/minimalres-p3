#pragma once

#include "p3_local_linear.h"
#include "p3_verification.h"

namespace p3 {

enum class LocalStatus {
    presented_mod_precision,
    reduced_mod_precision,
    zero_mod_precision,
    unresolved_missing_outgoing,
    unresolved_missing_incoming,
    unresolved_noncycle,
    unresolved_truncated_noncycle
};

const char* status_name(LocalStatus status);

struct LocalBases {
    // Global primitive basis indices in degrees s-1, s and s+1 at fixed t.
    std::vector<std::size_t> incoming, current, outgoing;
};

struct LocalBoundaryCandidate {
    SparseVector preimage, boundary;
};

struct LocalCycle {
    local::Vector cochain;
    CycleCheck cycle_check; // At input precision, with global residual indices.
};

struct LocalRelation {
    local::Vector coefficients, preimage, residual;
    int known_digits;
};

struct LocalFactor {
    LocalCycle cycle;
    local::Vector coordinates;
    int annihilator_exponent; // -1 means no visible relation at known_digits.
    int known_digits;
    local::Vector preimage;   // Present when annihilator_exponent >= 0.
};

struct LocalPresentation {
    LocalStatus status = LocalStatus::presented_mod_precision;
    int input_digits;
    int known_digits;
    int cutoff; // -1 when no outgoing map is available.
    std::vector<int> outgoing_pivot_valuations;
    std::vector<LocalCycle> generators;
    std::vector<LocalRelation> relations;
    std::vector<LocalFactor> cyclic_factors;
    std::size_t cycle_seed_count = 0;
    std::size_t boundary_seed_count = 0;
};

struct LocalReduction {
    LocalStatus status;
    int input_digits;
    int known_digits;
    CycleCheck cycle_check;
    local::Vector input, coordinates, normal_coordinates, preimage, residual;
    bool identity_verified = false;
};

// Reduce in one bidegree. The validated complex must outlive the reducer and
// remain unchanged. Sparse inputs use global primitive indices. Dense
// outputs use the corresponding local basis, or the listed cycle/factor basis
// for coordinates. Relation and reduction identities are modular at the
// stated precision.
class LocalReducer {
public:
    LocalReducer(const BoundedPrimitiveComplex& complex, int s, int t, int digits = -1,
                 const std::vector<SparseVector>& cycle_candidates = {},
                 const std::vector<LocalBoundaryCandidate>& boundary_candidates = {});

    const LocalBases& bases() const { return bases_; }
    const LocalPresentation& presentation() const { return presentation_; }
    LocalReduction reduce(const SparseVector& input) const;

private:
    const BoundedPrimitiveComplex& complex_;
    int s_;
    LocalBases bases_;
    LocalPresentation presentation_;

    Z3 input_modulus_, quotient_modulus_;
    std::size_t pivot_count_ = 0;
    local::Columns outgoing_coordinates_, kernel_coordinates_;
    local::Columns cycles_, preimage_basis_;
    local::Diagonalization incoming_form_;

    CycleCheck check_cycle(const local::Vector& cochain) const;
    local::Vector boundary(const local::Vector& preimage, int digits) const;
    local::Vector cycle_coordinates(const local::Vector& cochain) const;
    LocalCycle checked_cycle(local::Vector cochain) const;
    LocalRelation checked_relation(const local::Vector& coordinates,
                                   const local::Vector& preimage) const;
    LocalFactor factor(std::size_t index) const;
};

} // namespace p3
