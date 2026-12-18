#include "p3_bp_cofree.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace p3 {
namespace {

void check_layout(const FreeBPCoMod& module) {
    if (module.total_rank < 0 || module.position_of_gens.size() != module.generators.degree.size() ||
        module.position_of_gens.size() != module.generators.rank ||
        (module.position_of_gens.empty() != (module.total_rank == 0)))
        throw std::invalid_argument("inconsistent cofree module layout");
}

struct Summand {
    matrix_index begin, end;
    int degree;
};

Summand summand(const FreeBPCoMod& module, std::size_t cogenerator, const BP_Op& bp) {
    if (cogenerator >= module.position_of_gens.size())
        throw std::invalid_argument("cogenerator index outside the cofree module");
    const auto begin = module.position_of_gens[cogenerator];
    const auto rank = static_cast<matrix_index>(module.total_rank);
    const auto end = cogenerator + 1 == module.position_of_gens.size()
        ? rank : module.position_of_gens[cogenerator + 1];
    const auto degree = module.generators.degree[cogenerator];
    const auto bound = bp.mon_index.max_degree;
    if (degree < 0 || degree > bound || begin >= end || end > rank ||
        end - begin != bp.mon_index.ranksBelow.at(bound - degree))
        throw std::invalid_argument("invalid truncated cofree summand");
    return {begin, end, degree};
}

Summand summand_at(const FreeBPCoMod& module, matrix_index position, const BP_Op& bp) {
    if (position >= static_cast<matrix_index>(module.total_rank))
        throw std::invalid_argument("raw position outside the cofree module");
    const auto& starts = module.position_of_gens;
    const auto next = std::upper_bound(starts.begin(), starts.end(), position);
    if (next == starts.begin())
        throw std::invalid_argument("raw position has no cofree summand");
    return summand(module, next - starts.begin() - 1, bp);
}

int degree_at(const Summand& block, matrix_index position, const BP_Op& bp) {
    if (position < block.begin || position >= block.end)
        throw std::invalid_argument("raw position lies outside its cofree summand");
    return block.degree + total_deg(bp.mon_index.mon_array.at(position - block.begin));
}

int monomial_degree(exponent monomial, const BP_Op& bp) {
    if (bp.mon_index.mon_index.find(monomial) == bp.mon_index.mon_index.end())
        throw std::invalid_argument("monomial lies outside the saved BP structure tables");
    return total_deg(monomial);
}

void check_coefficient(const BP& coefficient, int degree, const BP_Op& bp) {
    for (const auto& monomial : coefficient.dataArray) {
        if (monomial.coeficient >= Z3_modulus)
            throw std::invalid_argument("noncanonical BP coefficient");
        if (monomial_degree(monomial.ind, bp) != degree)
            throw std::invalid_argument("inhomogeneous BP coefficient");
    }
}

void check_algebroid(const BPBP& coefficient, int degree, const BP_Op& bp) {
    for (const auto& monomial : coefficient.dataArray)
        check_coefficient(monomial.coeficient, degree - monomial_degree(monomial.ind, bp), bp);
}

void check_degree(int degree, const BP_Op& bp) {
    if (degree < 0 || degree > bp.mon_index.max_degree)
        throw std::invalid_argument("requested cofree row lies outside the stored internal degree range");
}

} // namespace

BPVector bp_project(const BPVector& raw, const FreeBPCoMod& target) {
    check_layout(target);
    BPVector result;
    const auto& starts = target.position_of_gens;
    for (const auto& term : raw.dataArray) {
        if (term.ind >= static_cast<matrix_index>(target.total_rank))
            throw std::invalid_argument("counit input lies outside the target cofree module");
        const auto match = std::lower_bound(starts.begin(), starts.end(), term.ind);
        if (match != starts.end() && *match == term.ind)
            result.push({static_cast<matrix_index>(match - starts.begin()), term.coeficient});
    }
    return result;
}

void bp_check_raw_row(const BPVector& row, const FreeBPCoMod& target,
                      int internal_degree, const BP_Op& bp) {
    check_layout(target);
    check_degree(internal_degree, bp);
    for (const auto& term : row.dataArray) {
        const auto block = summand_at(target, term.ind, bp);
        check_coefficient(term.coeficient, internal_degree - degree_at(block, term.ind, bp), bp);
    }
}

BPVector bp_expand_cogenerator(const BPBP& value, const FreeBPCoMod& target,
                               matrix_index cogenerator, int internal_degree,
                               BP_Op& bp) {
    check_layout(target);
    check_degree(internal_degree, bp);
    const auto block = summand(target, cogenerator, bp);
    const int local_degree = internal_degree - block.degree;
    check_algebroid(value, local_degree, bp);

    // This is the R2L expansion from BP_Op::algebroid2vector, with a
    // checked local offset before adding the summand's base position.
    BPVector result;
    const auto left = bp.R2L(value);
    for (const auto& term : left.dataArray) {
        const auto found = bp.mon_index.mon_index.find(term.ind);
        if (found == bp.mon_index.mon_index.end() || found->second >= block.end - block.begin)
            throw std::invalid_argument("expanded BP term lies outside its target summand");
        check_coefficient(term.coeficient, local_degree - total_deg(term.ind), bp);
        BP coefficient;
        for (const auto& monomial : term.coeficient.dataArray)
            if (monomial.coeficient != 0) coefficient.push(monomial);
        if (coefficient.size())
            result.push({block.begin + found->second, std::move(coefficient)});
    }
    // BP monomial indices are ordered by degree, then by packed exponent.
    result.sort();
    return result;
}

BPVector bp_adjoint_row(const std::vector<BPVector>& projections,
                        const FreeBPCoMod& source, const FreeBPCoMod& target,
                        matrix_index position, int shift, BP_Op& bp) {
    check_layout(source);
    check_layout(target);
    if (projections.size() != static_cast<std::size_t>(source.total_rank))
        throw std::invalid_argument("cofree projection does not cover all raw source positions");
    const auto block = summand_at(source, position, bp);
    const auto source_degree = degree_at(block, position, bp);
    const auto target_degree = static_cast<int64_t>(source_degree) + shift;
    if (target_degree < 0 || target_degree > bp.mon_index.max_degree)
        throw std::invalid_argument("shifted cofree row lies outside the stored internal degree range");

    // (1 tensor projection) coaction, with the right unit on the second
    // factor. Group contributions in the right-unit algebra before R2L.
    std::vector<BPBP> values(target.position_of_gens.size());
    const auto coactions = source.coaction(position);
    for (const auto& coaction : coactions.dataArray) {
        const auto degree = degree_at(block, coaction.ind, bp);
        check_algebroid(coaction.coeficient, source_degree - degree, bp);
        for (const auto& projection : projections[coaction.ind].dataArray) {
            const auto target_block = summand(target, projection.ind, bp);
            check_coefficient(projection.coeficient, degree + shift - target_block.degree, bp);
            auto contribution = bp.BPBP_opers.multiply(coaction.coeficient, bp.etaR(projection.coeficient));
            auto& value = values[projection.ind];
            value = bp.BPBP_opers.add(std::move(value), std::move(contribution));
        }
    }

    BPVector result;
    for (std::size_t cogen = 0; cogen < values.size(); ++cogen)
        if (values[cogen].size())
            result.direct_sum(bp_expand_cogenerator(values[cogen], target, cogen,
                                                    static_cast<int>(target_degree), bp), 0);
    return result;
}

} // namespace p3
