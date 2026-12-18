#include "p3_local_reduce.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace p3 {
namespace {

using local::Columns;
using local::Vector;
using local::apply;

using Indices = std::vector<std::size_t>;

Indices indices_at(const BoundedPrimitiveComplex& complex, int s, int t) {
    Indices indices;
    if(s >= 0 && s <= complex.bounds.resolution_length) {
        const auto& degrees = complex.degrees.at(s);
        for(std::size_t i = 0; i < degrees.size(); ++i)
            if(degrees[i] == t) indices.push_back(i);
    }
    return indices;
}

Vector dense(const SparseVector& vector, const Indices& indices, Z3 modulus) {
    Vector result(indices.size());
    Z3_Op z;
    for(const auto& term : vector) {
        const auto position = std::lower_bound(indices.begin(), indices.end(), term.index);
        if(position == indices.end() || *position != term.index)
            throw std::invalid_argument("primitive term lies outside the requested bidegree");
        if(term.coefficient >= Z3_modulus)
            throw std::invalid_argument("noncanonical primitive coefficient");
        auto& value = result[position - indices.begin()];
        value = z.add(value, term.coefficient) % modulus;
    }
    return result;
}

SparseVector sparse(const Vector& vector, const Indices& indices) {
    if(vector.size() != indices.size())
        throw std::logic_error("primitive vector dimension mismatch");
    SparseVector result;
    for(std::size_t i = 0; i < vector.size(); ++i)
        if(vector[i]) result.push_back({indices[i], vector[i]});
    return result;
}

Vector unit_vector(std::size_t size, std::size_t index) {
    Vector result(size);
    result.at(index) = 1;
    return result;
}

bool nonzero(const Vector& vector) {
    return std::any_of(vector.begin(), vector.end(), [](Z3 value) { return value != 0; });
}

// Select independent seed columns modulo 3, then complete with standard
// basis columns. The stored columns retain their original coefficients.
Columns preferred_basis(const Columns& candidates, std::size_t size, std::size_t& seed_count) {
    Columns basis, reduced;
    Indices pivots;
    for(std::size_t i = 0; i < candidates.size() + size && basis.size() < size; ++i) {
        Vector column = i < candidates.size() ? candidates[i]
                                              : unit_vector(size, i - candidates.size());
        Vector row = column;
        for(auto& value : row) value %= 3;
        for(std::size_t j = 0; j < pivots.size(); ++j) {
            const Z3 scale = row[pivots[j]];
            for(std::size_t k = 0; k < size; ++k)
                row[k] = (row[k] + 6 - scale * reduced[j][k]) % 3;
        }
        const auto pivot = std::find_if(row.begin(), row.end(), [](Z3 value) { return value != 0; });
        if(pivot == row.end()) continue;
        pivots.push_back(pivot - row.begin());
        const Z3 inverse = *pivot;
        for(auto& value : row) value = value * inverse % 3;
        reduced.push_back(std::move(row));
        basis.push_back(std::move(column));
        if(i < candidates.size()) ++seed_count;
    }
    return basis;
}

int64_t balanced(Z3 value, Z3 modulus) {
    value %= modulus;
    return value <= modulus/2 ? static_cast<int64_t>(value)
                              : -static_cast<int64_t>(modulus - value);
}

Z3 residue(int64_t value, Z3_Op& z) {
    return value >= 0 ? static_cast<Z3>(value) : z.minus(static_cast<Z3>(-value));
}

} // namespace

const char* status_name(LocalStatus status) {
    switch(status) {
    case LocalStatus::presented_mod_precision: return "presented_mod_precision";
    case LocalStatus::reduced_mod_precision: return "reduced_mod_precision";
    case LocalStatus::zero_mod_precision: return "zero_mod_precision";
    case LocalStatus::unresolved_missing_outgoing: return "unresolved_missing_outgoing";
    case LocalStatus::unresolved_missing_incoming: return "unresolved_missing_incoming";
    case LocalStatus::unresolved_noncycle: return "unresolved_noncycle";
    case LocalStatus::unresolved_truncated_noncycle: return "unresolved_truncated_noncycle";
    }
    throw std::logic_error("invalid local reduction status");
}

LocalReducer::LocalReducer(const BoundedPrimitiveComplex& complex, int s, int t, int digits,
                           const std::vector<SparseVector>& cycle_candidates,
                           const std::vector<LocalBoundaryCandidate>& boundary_candidates)
    : complex_(complex), s_(s) {
    if(s < 0 || s > complex.bounds.resolution_length || t < 0 || t > complex.bounds.max_internal_degree)
        throw std::invalid_argument("requested bidegree lies outside the recorded range");
    if(digits == -1) digits = complex.bounds.known_digits;
    if(digits < 1 || digits > complex.bounds.known_digits)
        throw std::invalid_argument("local precision exceeds the recorded digits or is less than one");

    bases_ = {indices_at(complex, s-1, t), indices_at(complex, s, t), indices_at(complex, s+1, t)};
    presentation_.input_digits = presentation_.known_digits = digits;
    input_modulus_ = quotient_modulus_ = modulus_for_digits(digits);
    presentation_.cutoff = complex.differentials.at(s).available
        ? complex.bounds.cutoff_for_source(s) : -1;
    if(!complex.differentials.at(s).available) {
        presentation_.status = LocalStatus::unresolved_missing_outgoing;
        return;
    }
    if(s > 0 && !complex.differentials.at(s-1).available) {
        presentation_.status = LocalStatus::unresolved_missing_incoming;
        return;
    }
    if(s > 0) {
        for(auto i : bases_.incoming)
            if(!complex.apply(s, complex.differentials.at(s-1).rows.at(i), digits).empty())
                throw std::invalid_argument("adjacent maps fail d^2 = 0 at the requested precision");
    }

    Columns outgoing;
    for(auto i : bases_.current)
        outgoing.push_back(dense(complex.differentials.at(s).rows.at(i), bases_.outgoing, input_modulus_));
    auto outgoing_form = local::diagonalize(outgoing, bases_.outgoing.size(), digits);
    presentation_.outgoing_pivot_valuations = std::move(outgoing_form.valuations);
    pivot_count_ = presentation_.outgoing_pivot_valuations.size();
    outgoing_coordinates_ = std::move(outgoing_form.domain_coordinates);
    const Columns kernel(outgoing_form.domain_basis.begin() + pivot_count_, outgoing_form.domain_basis.end());

    // A pivot 3^a forces the corresponding coordinate of an N-digit cycle
    // to be divisible by 3^(N-a). All such coordinates vanish at M.
    if(pivot_count_)
        presentation_.known_digits = digits - *std::max_element(
            presentation_.outgoing_pivot_valuations.begin(), presentation_.outgoing_pivot_valuations.end());
    quotient_modulus_ = modulus_for_digits(presentation_.known_digits);

    Columns seeds, preimage_seeds;
    for(const auto& candidate : cycle_candidates)
        seeds.push_back(dense(candidate, bases_.current, input_modulus_));
    Z3_Op z;
    for(const auto& candidate : boundary_candidates) {
        auto tag = dense(candidate.preimage, bases_.incoming, input_modulus_);
        auto image = dense(candidate.boundary, bases_.current, input_modulus_);
        if(!nonzero(image) || boundary(tag, digits) != image) continue;
        preimage_seeds.push_back(std::move(tag));
        int order = digits;
        for(Z3 value : image)
            if(value) order = std::min(order, static_cast<int>(z.valuation(value)));
        // The quotient has fewer known digits. Its balanced section becomes
        // a candidate at N only after a fresh cycle check below.
        for(auto& value : image) value = z.divide_with_precision(value, order, digits).value;
        seeds.push_back(std::move(image));
    }
    Columns seed_coordinates;
    for(const auto& seed : seeds) {
        if(check_cycle(seed).status != CycleStatus::cycle_mod_precision) continue;
        auto coordinates = apply(outgoing_coordinates_, seed, input_modulus_, bases_.current.size());
        const auto first_kernel = coordinates.begin() + pivot_count_;
        if(std::all_of(coordinates.begin(), first_kernel, [](Z3 value) { return value == 0; }))
            seed_coordinates.emplace_back(first_kernel, coordinates.end());
    }
    const auto kernel_basis = preferred_basis(seed_coordinates, kernel.size(), presentation_.cycle_seed_count);
    const auto basis_form = local::diagonalize(kernel_basis, kernel.size(), digits);
    if(basis_form.valuations != std::vector<int>(kernel.size(), 0))
        throw std::logic_error("preferred cycle coordinates do not form a basis");
    // If R B V = I, the inverse of the preferred basis B is V R.
    for(const auto& column : basis_form.codomain_coordinates)
        kernel_coordinates_.push_back(apply(basis_form.domain_basis, column, input_modulus_, kernel.size()));
    for(const auto& column : kernel_basis) {
        cycles_.push_back(apply(kernel, column, input_modulus_, bases_.current.size()));
        presentation_.generators.push_back(checked_cycle(cycles_.back()));
    }

    preimage_basis_ = preferred_basis(preimage_seeds, bases_.incoming.size(), presentation_.boundary_seed_count);
    Columns relations;
    for(const auto& preimage : preimage_basis_) {
        auto coordinates = cycle_coordinates(boundary(preimage, presentation_.known_digits));
        if(nonzero(coordinates))
            presentation_.relations.push_back(checked_relation(coordinates, preimage));
        relations.push_back(std::move(coordinates));
    }
    incoming_form_ = local::diagonalize(relations, cycles_.size(), presentation_.known_digits);
    for(std::size_t i = 0; i < cycles_.size(); ++i)
        presentation_.cyclic_factors.push_back(factor(i));
}

CycleCheck LocalReducer::check_cycle(const Vector& cochain) const {
    auto check = complex_.verify_cycle(s_, sparse(cochain, bases_.current), presentation_.input_digits);
    check.cutoff = presentation_.cutoff;
    return check;
}

Vector LocalReducer::boundary(const Vector& preimage, int digits) const {
    if(s_ == 0) return Vector(bases_.current.size());
    return dense(complex_.apply(s_-1, sparse(preimage, bases_.incoming), digits),
                 bases_.current, modulus_for_digits(digits));
}

Vector LocalReducer::cycle_coordinates(const Vector& cochain) const {
    auto coords = apply(outgoing_coordinates_, cochain, quotient_modulus_, bases_.current.size());
    const auto first_kernel = coords.begin() + pivot_count_;
    if(std::any_of(coords.begin(), first_kernel, [](Z3 value) { return value != 0; }))
        throw std::logic_error("outgoing pivot component survives at quotient precision");
    return apply(kernel_coordinates_, Vector(first_kernel, coords.end()), quotient_modulus_, cycles_.size());
}

LocalCycle LocalReducer::checked_cycle(Vector cochain) const {
    auto check = check_cycle(cochain);
    if(check.status != CycleStatus::cycle_mod_precision)
        throw std::logic_error("kernel basis vector fails its cycle check");
    return {std::move(cochain), std::move(check)};
}

LocalRelation LocalReducer::checked_relation(const Vector& coordinates, const Vector& preimage) const {
    const int digits = presentation_.known_digits;
    const Vector image = boundary(preimage, digits);
    const Vector sum = apply(cycles_, coordinates, quotient_modulus_, bases_.current.size());
    if(sum != image) throw std::logic_error("relation witness fails in the primitive basis");
    Vector saved_preimage = preimage;
    for(auto& value : saved_preimage) value %= quotient_modulus_;
    return {coordinates, std::move(saved_preimage), Vector(bases_.current.size()), digits};
}

LocalFactor LocalReducer::factor(std::size_t index) const {
    const auto& coordinates = incoming_form_.codomain_basis[index];
    const int order = index < incoming_form_.valuations.size() ? incoming_form_.valuations[index] : -1;
    Z3_Op z;
    Vector lifted;
    for(auto value : coordinates) lifted.push_back(residue(balanced(value, quotient_modulus_), z));
    auto cycle = checked_cycle(apply(cycles_, lifted, input_modulus_, bases_.current.size()));
    Vector preimage;
    if(order >= 0) {
        preimage = apply(preimage_basis_, incoming_form_.domain_basis[index],
                         quotient_modulus_, bases_.incoming.size());
        Vector relation = coordinates;
        for(auto& value : relation) value = z.multiply(value, z.power_p(order));
        checked_relation(relation, preimage);
    }
    return {std::move(cycle), coordinates, order, presentation_.known_digits, std::move(preimage)};
}

LocalReduction LocalReducer::reduce(const SparseVector& input) const {
    LocalReduction result;
    result.input_digits = result.known_digits = presentation_.input_digits;
    result.input = dense(input, bases_.current, input_modulus_);
    result.cycle_check = check_cycle(result.input);
    result.status = presentation_.status;
    if(result.cycle_check.status == CycleStatus::noncycle)
        result.status = LocalStatus::unresolved_noncycle;
    if(result.cycle_check.status == CycleStatus::truncated_noncycle)
        result.status = LocalStatus::unresolved_truncated_noncycle;
    if(result.status != LocalStatus::presented_mod_precision) return result;

    const auto& form = incoming_form_;
    auto normal = apply(form.codomain_coordinates, cycle_coordinates(result.input),
                        quotient_modulus_, cycles_.size());
    Vector multiples(bases_.incoming.size());
    Z3_Op z;
    for(std::size_t i = 0; i < form.valuations.size(); ++i) {
        const int64_t value = balanced(normal[i], quotient_modulus_);
        const int64_t divisor = static_cast<int64_t>(z.power_p(form.valuations[i]));
        // Euclidean division of the chosen balanced integer representative.
        // The quotient is a witness coefficient, whose identity is checked below.
        int64_t quotient = value / divisor;
        int64_t remainder = value % divisor;
        if(remainder < 0) {
            remainder += divisor;
            --quotient;
        }
        multiples[i] = residue(quotient, z);
        normal[i] = static_cast<Z3>(remainder);
    }
    result.coordinates = apply(form.codomain_basis, normal, quotient_modulus_, cycles_.size());
    const auto source = apply(form.domain_basis, multiples, quotient_modulus_, bases_.incoming.size());
    result.preimage = apply(preimage_basis_, source, quotient_modulus_, bases_.incoming.size());

    result.known_digits = presentation_.known_digits;
    const auto cycle_sum = apply(cycles_, result.coordinates, quotient_modulus_, bases_.current.size());
    const auto image = boundary(result.preimage, result.known_digits);
    result.residual.resize(bases_.current.size());
    for(std::size_t i = 0; i < result.residual.size(); ++i)
        result.residual[i] = z.add(z.add(result.input[i], z.minus(cycle_sum[i])),
                                   z.minus(image[i])) % quotient_modulus_;
    if(nonzero(result.residual))
        throw std::logic_error("reduction identity fails in the primitive basis");
    result.status = nonzero(normal) ? LocalStatus::reduced_mod_precision : LocalStatus::zero_mod_precision;
    result.normal_coordinates = std::move(normal);
    result.identity_verified = true;
    return result;
}

} // namespace p3
