#include "p3_verification.h"
#include <algorithm>
#include <map>
#include <stdexcept>
#include <utility>

namespace p3 {

Bounds::Bounds(int t, int length, int digits, int cutoff, int report_max)
    : max_internal_degree(t), resolution_length(length), known_digits(digits),
      report_s_max(report_max == -1 ? length : report_max),
      constant_bockstein_cutoff(cutoff) {
    validate();
}

void Bounds::validate() const {
    if(max_internal_degree < 0 || max_internal_degree > 511)
        throw std::invalid_argument("internal degree must be between 0 and 511");
    if(resolution_length < 0 || resolution_length > 39)
        throw std::invalid_argument("resolution length must be between 0 and 39");
    if(known_digits < 1 || known_digits > Z3_precision)
        throw std::invalid_argument("known digits must be between 1 and 40");
    if(report_s_max < 0 || report_s_max > resolution_length)
        throw std::invalid_argument("report s maximum must lie inside the saved resolution");
    if(constant_bockstein_cutoff < -1 || constant_bockstein_cutoff >= known_digits)
        throw std::invalid_argument("Bockstein cutoff must be smaller than known digits");
    if(constant_bockstein_cutoff == -1 && resolution_length > known_digits)
        throw std::invalid_argument("legacy filtration budget reaches beyond known digits; supply a smaller explicit cutoff");
}

int Bounds::cutoff_for_source(int s) const {
    if(s < 0 || s > resolution_length)
        throw std::out_of_range("cohomological degree lies outside the saved resolution");
    if(s == resolution_length) return -1;
    return constant_bockstein_cutoff >= 0
        ? constant_bockstein_cutoff : resolution_length-s-1;
}

const char* status_name(CycleStatus status) {
    switch(status) {
    case CycleStatus::cycle_mod_precision: return "cycle_mod_precision";
    case CycleStatus::noncycle: return "noncycle";
    case CycleStatus::truncated_noncycle: return "truncated_noncycle";
    case CycleStatus::unknown_missing_differential: return "unknown_missing_differential";
    }
    throw std::logic_error("invalid cycle status");
}

Z3 modulus_for_digits(int digits) {
    if(digits < 1 || digits > Z3_precision)
        throw std::invalid_argument("known digits must be between 1 and 40");
    Z3 result = 1;
    for(int i=0; i<digits; ++i) result *= 3;
    return result;
}

std::string balanced_coefficient(Z3 coefficient, int digits) {
    const Z3 modulus = modulus_for_digits(digits);
    const Z3 residue = coefficient % modulus;
    if(residue <= modulus/2) return std::to_string(residue);
    return "-" + std::to_string(modulus-residue);
}

BoundedPrimitiveComplex::BoundedPrimitiveComplex(
        const Bounds& requested, std::vector<std::vector<int>> basis_degrees,
        std::vector<Differential> maps)
    : bounds(requested), degrees(std::move(basis_degrees)),
      differentials(std::move(maps)) {
    validate();
}

void BoundedPrimitiveComplex::validate() const {
    bounds.validate();
    const std::size_t expected = static_cast<std::size_t>(bounds.resolution_length+1);
    if(degrees.size() != expected || differentials.size() != expected)
        throw std::invalid_argument("complex dimensions do not match the recorded bounds");
    for(std::size_t s=0; s<degrees.size(); ++s) {
        for(int degree : degrees[s])
            if(degree < 0 || degree > bounds.max_internal_degree)
                throw std::invalid_argument("basis degree lies outside the internal-degree bound");
        const Differential& map = differentials[s];
        if(!map.available) {
            if(!map.rows.empty())
                throw std::invalid_argument("unavailable differential has matrix rows");
            continue;
        }
        if(s+1 >= degrees.size())
            throw std::invalid_argument("outgoing differential has no recorded target module");
        if(map.rows.size() != degrees[s].size())
            throw std::invalid_argument("differential source rank mismatch");
        for(std::size_t i=0; i<map.rows.size(); ++i)
            for(const SparseTerm& term : map.rows[i]) {
                if(term.index >= degrees[s+1].size())
                    throw std::out_of_range("differential target index lies outside its module");
                if(term.coefficient >= Z3_modulus)
                    throw std::invalid_argument("noncanonical stored coefficient");
                if(degrees[s][i] != degrees[s+1][term.index])
                    throw std::invalid_argument("differential changes internal degree");
            }
    }
}

int BoundedPrimitiveComplex::check_digits(int digits) const {
    const int result = digits == -1 ? bounds.known_digits : digits;
    if(result < 1 || result > bounds.known_digits)
        throw std::invalid_argument("cycle check cannot exceed available coefficient precision");
    return result;
}

void BoundedPrimitiveComplex::validate_vector(int s, const SparseVector& vector) const {
    if(s < 0 || static_cast<std::size_t>(s) >= degrees.size())
        throw std::out_of_range("cochain degree lies outside the saved complex");
    int internal_degree = -1;
    for(const SparseTerm& term : vector) {
        // Check even a zero coefficient: malformed indices must not be hidden
        // by projection to a lower precision.
        if(term.index >= degrees[s].size())
            throw std::out_of_range("cochain index lies outside its module");
        if(term.coefficient >= Z3_modulus)
            throw std::invalid_argument("noncanonical cochain coefficient");
        if(internal_degree < 0) internal_degree = degrees[s][term.index];
        if(degrees[s][term.index] != internal_degree)
            throw std::invalid_argument("cochain vector mixes internal degrees");
    }
}

SparseVector BoundedPrimitiveComplex::apply(int s, const SparseVector& vector,
                                          int known_digits) const {
    const int digits = check_digits(known_digits);
    validate_vector(s, vector);
    if(!differentials[s].available)
        throw std::logic_error("outgoing differential is not recorded");
    Z3_Op z;
    const Z3 modulus = modulus_for_digits(digits);
    std::map<std::size_t,Z3> accumulated;
    for(const SparseTerm& term : vector)
        for(const SparseTerm& image : differentials[s].rows[term.index])
            accumulated[image.index] = z.add(accumulated[image.index],
                z.multiply(term.coefficient, image.coefficient));
    SparseVector result;
    for(const auto& term : accumulated) {
        const Z3 coefficient = term.second % modulus;
        if(coefficient) result.push_back({term.first, coefficient});
    }
    return result;
}

CycleCheck BoundedPrimitiveComplex::verify_cycle(int s, const SparseVector& vector,
                                                int known_digits) const {
    const int digits = check_digits(known_digits);
    validate_vector(s, vector);
    CycleCheck result;
    result.known_digits = digits;
    result.cutoff = bounds.cutoff_for_source(s);
    result.residual_min_valuation = -1;
    if(!differentials[s].available) {
        result.status = CycleStatus::unknown_missing_differential;
        return result;
    }
    result.residual = apply(s, vector, digits);
    if(result.residual.empty()) {
        result.status = CycleStatus::cycle_mod_precision;
        return result;
    }
    Z3_Op z;
    result.residual_min_valuation = digits;
    for(const SparseTerm& term : result.residual)
        result.residual_min_valuation = std::min(result.residual_min_valuation,
                                               static_cast<int>(z.valuation(term.coefficient)));
    result.status = result.residual_min_valuation > result.cutoff
        ? CycleStatus::truncated_noncycle : CycleStatus::noncycle;
    return result;
}

ChainCheck BoundedPrimitiveComplex::verify_chain() const {
    validate();
    ChainCheck result = {true, 0, 0, bounds.known_digits};
    for(std::size_t s=0; s<differentials.size(); ++s) {
        if(!differentials[s].available) continue;
        for(const SparseVector& row : differentials[s].rows) {
            ++result.rows_checked;
            if(s+1 < differentials.size() && differentials[s+1].available) {
                ++result.compositions_checked;
                // Apply validates that each row is homogeneous before testing
                // the composition; cutoff never suppresses a nonzero d^2.
                if(!apply(static_cast<int>(s+1), row).empty()) result.verified = false;
            }
        }
    }
    return result;
}

} // namespace p3
