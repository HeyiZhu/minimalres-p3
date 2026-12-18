#pragma once

#include "Z3.h"
#include <cstddef>
#include <vector>

namespace p3 {
namespace local {

using Vector = std::vector<Z3>;
using Columns = std::vector<Vector>;

struct Diagonalization {
    std::vector<int> valuations;
    Columns domain_basis;
    Columns domain_coordinates;
    Columns codomain_basis;
    Columns codomain_coordinates;
};

// Apply a column matrix modulo a power of 3 dividing 3^40. The row count
// specifies the target even when the domain has dimension zero.
Vector apply(const Columns& columns, const Vector& vector, Z3 modulus, std::size_t rows);

// Return verified inverse changes of basis modulo 3^digits, with
// codomain_coordinates * columns * domain_basis diagonal. The nonzero
// entries are 3^a for the pivot valuations a, in order.
Diagonalization diagonalize(const Columns& columns, std::size_t rows, int digits);

} // namespace local
} // namespace p3
