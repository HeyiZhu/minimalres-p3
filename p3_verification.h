#pragma once

#include "Z3.h"
#include <cstddef>
#include <string>
#include <vector>

// The types in this file describe bounded congruence computations. They do not
// claim exact cycles over Z_(3), Ext generators, or minimal torsion orders.
namespace p3 {

struct Bounds {
    int max_internal_degree;
    int resolution_length;
    int known_digits;
    int report_s_max;
    int constant_bockstein_cutoff; // -1 retains the legacy L-s-1 budget.

    Bounds(int t, int length, int digits = Z3_precision,
           int cutoff = -1, int report_max = -1);
    void validate() const;
    int cutoff_for_source(int s) const; // -1 means no recorded outgoing map.
};

struct SparseTerm {
    std::size_t index;
    Z3 coefficient;
};
typedef std::vector<SparseTerm> SparseVector;

struct Differential {
    bool available;
    std::vector<SparseVector> rows;
    Differential() : available(false) {}
};

enum class CycleStatus {
    cycle_mod_precision,
    noncycle,
    truncated_noncycle,
    unknown_missing_differential
};

const char* status_name(CycleStatus status);
Z3 modulus_for_digits(int digits);
std::string balanced_coefficient(Z3 coefficient, int digits);

struct CycleCheck {
    CycleStatus status;
    int known_digits;
    int cutoff;
    int residual_min_valuation; // -1 for a zero residual or missing map.
    SparseVector residual;
};

struct ChainCheck {
    bool verified;
    std::size_t rows_checked;
    std::size_t compositions_checked;
    int known_digits;
};

class BoundedPrimitiveComplex {
public:
    Bounds bounds;
    // degrees[s][i] is the full internal degree of basis element i in C^s.
    std::vector<std::vector<int>> degrees;
    // differentials[s] is C^s -> C^(s+1). The final slot is unavailable.
    std::vector<Differential> differentials;

    BoundedPrimitiveComplex(const Bounds& requested,
                            std::vector<std::vector<int>> basis_degrees,
                            std::vector<Differential> maps);
    void validate() const;
    SparseVector apply(int s, const SparseVector& vector,
                       int known_digits = -1) const;
    CycleCheck verify_cycle(int s, const SparseVector& vector,
                            int known_digits = -1) const;
    ChainCheck verify_chain() const;

private:
    int check_digits(int digits) const;
    void validate_vector(int s, const SparseVector& vector) const;
};

} // namespace p3
