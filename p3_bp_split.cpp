#include "p3_bp_split.h"

#include <stdexcept>
#include <string>
#include <utility>

namespace p3 {
namespace {

// The legacy module routines can retain explicit zero terms after scalar
// multiplication in Z/(3^40). Drop them at both levels of the sparse vector.
BPVector without_zeros(const BPVector& vector, BP_Op& bp) {
    BPVector result;
    for(const auto& term : vector.dataArray) {
        BP coefficient;
        for(const auto& monomial : term.coeficient.dataArray)
            if(!bp.Z3_oper->isZero(monomial.coeficient)) coefficient.push(monomial);
        if(!bp.isZero(coefficient)) result.push({term.ind, std::move(coefficient)});
    }
    return result;
}

void subtract_multiple(BPVector& row, const BPVector& pivot_row,
                       const BP& scale, BP_Op& bp) {
    auto& mod = bp.BPMod_opers;
    auto term = mod.scalor_mult(bp.minus(scale), pivot_row);
    row = without_zeros(mod.add(std::move(row), std::move(term)), bp);
}

} // namespace

std::vector<BPVector> bp_prescribed_projection(const matrix_mem<BP>& injection,
                                             const std::vector<BPVector>& prescribed,
                                             std::size_t raw_rank, BP_Op& bp) {
    if(prescribed.size() != injection.rank || injection.rank > raw_rank)
        throw std::invalid_argument("prescribed BP solve has inconsistent ranks");

    std::vector<BPVector> rows, rhs = prescribed;
    rows.reserve(injection.rank);
    for(matrix_index i = 0; i < injection.rank; ++i) {
        const auto row = injection.find(i);
        for(const auto& term : row.dataArray)
            if(term.ind >= raw_rank)
                throw std::invalid_argument("injection row references a position outside its raw module");
        rows.push_back(without_zeros(row, bp));
    }
    auto& mod = bp.BPMod_opers;
    std::vector<matrix_index> pivots;
    pivots.reserve(rows.size());

    // Every finalized row is zero at the other finalized pivot columns.
    // Consequently each forward cancellation keeps previously cleared
    // columns clear, even if the pivot order differs from position order.
    const auto clear_pivot = [&](std::size_t row, std::size_t pivot) {
        const BP scale = mod.component(pivots[pivot], rows[row]);
        if(bp.isZero(scale)) return;
        subtract_multiple(rows[row], rows[pivot], scale, bp);
        subtract_multiple(rhs[row], rhs[pivot], scale, bp);
    };

    for(std::size_t i = 0; i < rows.size(); ++i) {
        for(std::size_t j = 0; j < i; ++j) clear_pivot(i, j);
        const auto p = mod.first_invertible(rows[i]);
        if(p == rows[i].size())
            throw std::runtime_error("no constant unit pivot for BP injection row " + std::to_string(i));
        const auto& term = rows[i].dataArray[p];
        const BP inverse = bp.inverse(term.coeficient);
        pivots.push_back(term.ind);
        rows[i] = without_zeros(mod.scalor_mult(inverse, rows[i]), bp);
        rhs[i] = without_zeros(mod.scalor_mult(inverse, rhs[i]), bp);
        for(std::size_t j = 0; j < i; ++j) clear_pivot(j, i);
    }

    std::vector<BPVector> result(raw_rank);
    for(std::size_t i = 0; i < pivots.size(); ++i)
        result[pivots[i]] = std::move(rhs[i]);

    // Check the returned projection on the original, unmodified equations.
    for(matrix_index i = 0; i < injection.rank; ++i) {
        BPVector image;
        const auto row = injection.find(i);
        for(const auto& term : row.dataArray)
            image = mod.add(std::move(image), mod.scalor_mult(term.coeficient, result[term.ind]));
        auto residual = mod.add(std::move(image), mod.minus(prescribed[i]));
        if(!mod.isZero(without_zeros(residual, bp)))
            throw std::runtime_error("prescribed BP value failed verification on injection row " + std::to_string(i));
    }
    return result;
}

} // namespace p3
