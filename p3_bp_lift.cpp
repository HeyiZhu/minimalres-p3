#include "p3_bp_lift.h"

#include "BPcomplex.h"
#include "p3_bp_split.h"
#include "p3_verification.h"

#include <algorithm>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace p3 {
namespace {

BPVector project_precision(const BPVector& input, Z3 modulus) {
    BPVector result;
    for(const auto& term : input.dataArray) {
        BP polynomial;
        for(const auto& monomial : term.coeficient.dataArray) {
            const Z3 coefficient = monomial.coeficient % modulus;
            if(coefficient) polynomial.push({monomial.ind, coefficient});
        }
        if(polynomial.size()) result.push({term.ind, std::move(polynomial)});
    }
    return result;
}

template<class Row>
BPVector evaluate(const BPVector& input, Row row, BP_Op& bp) {
    BPVector result;
    auto& module = bp.BPMod_opers;
    for(const auto& term : input.dataArray)
        result = module.add(std::move(result), module.scalor_mult(term.coeficient, row(term.ind)));
    return project_precision(result, Z3_modulus);
}

BPVector apply(const BPRawMap& map, const BPVector& input, BP_Op& bp) {
    return evaluate(input, [&map](matrix_index i) -> const BPVector& { return map.at(i); }, bp);
}

BPVector apply(const matrix_mem<BP>& map, const BPVector& input, BP_Op& bp) {
    return evaluate(input, [&map](matrix_index i) {
        if(i >= map.rank) throw std::logic_error("split map input lies outside its source");
        return map.find(i);
    }, bp);
}

void check_equal(const BPVector& left, const BPVector& right, BP_Op& bp, Z3 modulus,
                 const std::string& message) {
    auto& module = bp.BPMod_opers;
    auto residual = module.add(left, module.minus(right));
    residual = project_precision(residual, modulus);
    if(residual.size()) throw std::runtime_error(message + "; residual=" + module.output(residual));
}

BPVector basis_vector(matrix_index index, BP_Op& bp) {
    return bp.BPMod_opers.singleton(index, bp.unit(1));
}

primitive_data primitive_basis(BP_Op& bp, const FreeBPCoMod& module) {
    return primitive_data::primitive_maker(module, &bp.mon_index);
}

SparseVector normalized_primitives(BP_Op& bp, const primitive_data& basis,
                                   int degree, const SparseVector& input,
                                   Z3 modulus, int filtration = -1) {
    if(degree < 0 || degree > static_cast<int>(bp.maxDeg))
        throw std::invalid_argument("primitive bidegree exceeds the saved internal degree");
    std::map<std::size_t,Z3> coefficients;
    for(const auto& term : input) {
        if(term.index >= basis.size() || basis.gen_deg[term.index] != degree) {
            std::ostringstream message;
            if(filtration >= 0) message << 'p' << filtration << '_' << term.index;
            else message << "primitive index " << term.index;
            if(term.index >= basis.size())
                message << " lies outside the saved primitive basis of size " << basis.size();
            else
                message << " (" << basis[term.index].output() << ") has internal degree t="
                        << basis.gen_deg[term.index];
            if(filtration >= 0) message << "; requested (s,t)=(" << filtration << ',' << degree << ')';
            else message << "; requested t=" << degree;
            throw std::invalid_argument(message.str());
        }
        if(term.coefficient >= Z3_modulus)
            throw std::invalid_argument("noncanonical primitive coefficient");
        auto& value = coefficients[term.index];
        value = bp.Z3_oper->add(value, term.coefficient) % modulus;
    }
    SparseVector result;
    for(const auto& term : coefficients)
        if(term.second) result.push_back({term.first,term.second});
    return result;
}

BPVector raw_differential(const SavedBPResolution& saved, int s,
                          const BPVector& input, BP_Op& bp) {
    if(s < 0 || s >= static_cast<int>(saved.projections.size()))
        throw std::invalid_argument("product cycle check needs a stored outgoing differential");
    const auto& stored = saved.projections[s];
    std::vector<BPVector> projection;
    for(matrix_index i = 0; i < stored.rank; ++i) projection.push_back(stored.find(i));
    return evaluate(input, [&](matrix_index i) {
        return bp_adjoint_row(projection, saved.cofree[s], saved.cofree[s+1], i, 0, bp);
    }, bp);
}

BPVector embed_coordinates(BP_Op& bp, const FreeBPCoMod& module, const primitive_data& basis,
                           int degree, const SparseVector& canonical) {
    BPVector result;
    for(const auto& term : canonical) {
        const auto& primitive = basis.at(term.index);
        auto raw = bp_expand_cogenerator(bp.etaR(bp.monomial(primitive.coeficient)),
                                        module, primitive.gen_pos, degree, bp);
        const auto scalar = bp.monomial(0, term.coefficient);
        result = bp.BPMod_opers.add(std::move(result), bp.BPMod_opers.scalor_mult(scalar, raw));
    }
    result = project_precision(result, Z3_modulus);
    bp_check_raw_row(result, module, degree, bp);
    return result;
}

BPRawMap extend(const std::vector<BPVector>& projection, const SavedBPResolution& saved,
                int source, int target, int shift_t, int bound, BP_Op& bp) {
    BPRawMap result;
    const auto& degrees = saved.raw_degrees.at(source);
    for(matrix_index i = 0; i < degrees.size(); ++i) {
        if(degrees[i] > bound) continue;
        auto image = bp_adjoint_row(projection, saved.cofree.at(source),
                                    saved.cofree.at(target), i, shift_t, bp);
        bp_check_raw_row(image, saved.cofree.at(target), degrees[i]+shift_t, bp);
        check_equal(bp_project(image, saved.cofree.at(target)), projection.at(i),
                    bp, Z3_modulus, "cofree adjunction failed its projection check");
        result.emplace(i, std::move(image));
    }
    return result;
}

std::vector<BPRawMap> checked_differentials(const SavedBPResolution& saved, int last,
                                            int bound, BP_Op& bp) {
    if(last < 1 || last > static_cast<int>(saved.projections.size()))
        throw std::invalid_argument("signed check needs one more source and target term in the saved resolution");
    if(bound < 0 || bound > static_cast<int>(bp.maxDeg))
        throw std::invalid_argument("source degree plus the lift shift exceeds the saved internal degree");
    std::vector<BPRawMap> result;
    for(int k = 0; k < last; ++k) {
        const auto& stored = saved.projections.at(k);
        std::vector<BPVector> projection;
        for(matrix_index i = 0; i < stored.rank; ++i) projection.push_back(stored.find(i));
        auto map = extend(projection, saved, k, k+1, 0, bound, bp);
        const auto& target = saved.cofree[k+1];
        for(const auto& row : map)
            check_equal(projection[row.first],
                        bp_project(apply(saved.injections[k+1], saved.quotients[k].find(row.first), bp), target),
                        bp, Z3_modulus, "differential projection disagrees with saved split data at k="
                        + std::to_string(k) + ", raw position " + std::to_string(row.first));

        // The saved quotient can omit columns unused by the next cogenerator
        // projection. Check the proposed preimages against the full d, which
        // is reconstructed from its saved projection by adjunction.
        for(matrix_index x = 0; x < saved.modeled_degrees[k+1].size(); ++x) {
            if(saved.modeled_degrees[k+1][x] > bound) continue;
            const auto p = saved.quotient_sections[k][x];
            check_equal(map.at(p), saved.injections[k+1].find(x), bp, Z3_modulus,
                        "saved section fails d(p)=i(x) at k=" + std::to_string(k)
                        + ", modeled index " + std::to_string(x));
        }
        if(k)
            for(const auto& row : result.back())
                check_equal(apply(map, row.second, bp), {}, bp, Z3_modulus,
                            "reconstructed raw d^2 is nonzero at k=" + std::to_string(k-1)
                            + ", raw position " + std::to_string(row.first));
        result.push_back(std::move(map));
    }
    return result;
}

std::string basis_label(const FreeBPCoMod& module, int s, matrix_index i, const BP_Op& bp) {
    const auto generator = module.findPos(i);
    const auto monomial = bp.mon_index.mon_array.at(i - module.position_of_gens.at(generator));
    return ::output(monomial, "t") + "[" + std::to_string(s) + "-" + std::to_string(generator) + "]";
}

std::string format_vector(const BPVector& vector, const FreeBPCoMod& module, int s,
                          int digits, const BP_Op& bp) {
    const auto projected = project_precision(vector, modulus_for_digits(digits));
    std::ostringstream out;
    bool first = true;
    for(const auto& term : projected.dataArray)
        for(const auto& monomial : term.coeficient.dataArray) {
            if(!first) out << " + ";
            const auto coefficient = balanced_coefficient(monomial.coeficient, digits);
            if(coefficient != "1") out << "(" << coefficient << ")*";
            if(monomial.ind) out << ::output(monomial.ind, "v") << "*";
            out << basis_label(module, s, term.ind, bp);
            first = false;
        }
    return first ? "0" : out.str();
}

BPSignedLift build_lift(BP_Op& bp, const SavedBPResolution& saved,
                        const std::vector<BPRawMap>& differentials, int checked_degree,
                        int shift_s, int shift_t, const BPVector* multiplier,
                        int through_s, int source_degree, int digits, std::ostream* trace) {
    if(shift_s < 0 || through_s < 0 || through_s >= static_cast<int>(differentials.size()) - shift_s)
        throw std::invalid_argument("signed check needs one more source and target term in the saved resolution");
    if(shift_t < 0 || source_degree < 0 || source_degree > checked_degree - shift_t)
        throw std::invalid_argument("source degree plus the lift shift exceeds the saved internal degree");
    const Z3 modulus = modulus_for_digits(digits);
    BPSignedLift result{shift_s, shift_t, source_degree, digits, {}, {}, {}};
    const auto& initial = saved.cofree[0];
    if(saved.modeled_degrees[0] != std::vector<int>{0} ||
       initial.generators.degree != std::vector<int>{0})
        throw std::runtime_error("expected the sphere resolution with one degree-zero cogenerator");
    const auto augmentation = saved.injections[0].find(0);
    const auto unit_position = initial.position_of_gens[0];
    check_equal(augmentation, basis_vector(unit_position, bp), bp, Z3_modulus,
                "sphere augmentation is not the expected unit in the saved basis");

    result.cocycle = augmentation;
    if(multiplier) {
        result.cocycle = *multiplier;
    } else if(shift_s) {
        const auto& target = saved.cofree[1];
        const auto& degrees = target.generators.degree;
        const auto generator = std::find(degrees.begin(), degrees.end(), shift_t);
        if(generator == degrees.end() || std::find(generator+1, degrees.end(), shift_t) != degrees.end())
            throw std::runtime_error("expected one degree-four cogenerator for alpha1");
        result.cocycle = basis_vector(target.position_of_gens[generator-degrees.begin()], bp);
        const auto v1 = bp_expand_cogenerator(bp.etaR(bp.monomial(vars(1))), initial, 0, 4, bp);
        check_equal(apply(differentials[0], v1, bp),
                    bp.BPMod_opers.scalor_mult(bp.unit(3), result.cocycle), bp, Z3_modulus,
                    "saved alpha1 has unexpected normalization: d(eta_R(v1)[0-0]) must equal 3 alpha1");
    }
    check_equal(apply(differentials[shift_s], result.cocycle, bp), {}, bp, multiplier ? modulus : Z3_modulus,
                "lift multiplier is not a primitive cycle at the requested precision");
    const bool scalar_lift = shift_s == 0 && shift_t == 0;
    // A degree-zero sphere endomorphism is scalar multiplication. This also
    // covers the explicit zero cochain and arbitrary 3-local scalar residues.
    const BP scalar = scalar_lift ? bp.BPMod_opers.component(unit_position, result.cocycle) : BP{};
    const bool odd = (shift_s % 2) != 0;

    for(int k = 0; k <= through_s + 1; ++k) {
        const auto& source = saved.cofree[k];
        const auto& target = saved.cofree[k+shift_s];
        std::vector<BPVector> projection;
        if(scalar_lift) {
            projection.resize(source.total_rank);
            for(matrix_index j = 0; j < source.position_of_gens.size(); ++j)
                if(source.generators.degree[j] <= source_degree && !bp.isZero(scalar))
                    projection[source.position_of_gens[j]] = bp.BPMod_opers.singleton(j, scalar);
        } else {
            matrix_mem<BP> injection;
            std::vector<BPVector> prescribed;
            for(matrix_index x = 0; x < saved.modeled_degrees[k].size(); ++x) {
                if(saved.modeled_degrees[k][x] > source_degree) continue;
                injection.insert(prescribed.size(), saved.injections[k].find(x));
                if(k == 0) {
                    prescribed.push_back(bp_project(result.cocycle, target));
                } else {
                    const auto p = saved.quotient_sections[k-1][x];
                    // The checked section satisfies d(p)=i_k(x). The signed
                    // square at p prescribes F^k(i_k(x)).
                    auto image = apply(differentials[k+shift_s-1], result.components[k-1].at(p), bp);
                    if(odd) image = bp.BPMod_opers.minus(image);
                    prescribed.push_back(bp_project(image, target));
                }
            }
            projection = bp_prescribed_projection(injection, prescribed, source.total_rank, bp);
        }
        auto component = extend(projection, saved, k, k+shift_s, shift_t, source_degree, bp);
        if(scalar_lift)
            for(const auto& row : component)
                check_equal(row.second, bp.BPMod_opers.scalor_mult(scalar, basis_vector(row.first, bp)),
                            bp, modulus, "scalar lift differs from the scalar endomorphism");
        result.components.push_back(std::move(component));
    }

    const auto image_of_unit = apply(result.components[0], augmentation, bp);
    check_equal(image_of_unit, result.cocycle, bp, modulus, "lift fails the augmentation condition");
    if(trace) {
        *trace << "F^0(augmentation) = "
               << format_vector(image_of_unit, saved.cofree[shift_s], shift_s, digits, bp) << '\n';
        if(!multiplier && shift_s) *trace << "d(eta_R(v1)[0-0]) = 3 alpha1\n";
    }

    for(int k = 0; k <= through_s; ++k) {
        BPChainSquare square;
        for(const auto& row : result.components[k]) {
            const auto& d_source = differentials[k].at(row.first);
            const auto left = apply(differentials[k+shift_s], row.second, bp);
            const auto right = apply(result.components[k+1], d_source, bp);
            const auto signed_right = odd ? bp.BPMod_opers.minus(right) : right;
            const auto context = "signed chain identity failed at s=" + std::to_string(k)
                               + ", raw position " + std::to_string(row.first);
            check_equal(left, signed_right, bp, modulus, context);
            ++square.rows_checked;
            if(project_precision(left, modulus).size()) {
                ++square.nonzero_rows;
                if(trace) {
                    const int target = k+shift_s+1;
                    *trace << "k=" << k << " source=" << basis_label(saved.cofree[k], k, row.first, bp)
                           << " t=" << saved.raw_degrees[k][row.first]
                           << " | F=" << format_vector(row.second, saved.cofree[target-1], target-1, digits, bp)
                           << " | d=" << format_vector(d_source, saved.cofree[k+1], k+1, digits, bp)
                           << " | dF=" << format_vector(left, saved.cofree[target], target, digits, bp)
                           << " | Fd=" << format_vector(right, saved.cofree[target], target, digits, bp) << '\n';
                }
            }
        }
        result.squares.push_back(square);
    }
    return result;
}

} // namespace

BPSignedLift build_bp_lift(BP_Op& bp, const SavedBPResolution& saved, BPSphereClass cls,
                           int through_s, int source_degree, int digits, std::ostream* trace) {
    const int shift_s = cls == BPSphereClass::alpha1 ? 1 : 0;
    const int shift_t = 4 * shift_s;
    const int bound = source_degree + shift_t;
    const auto differentials = checked_differentials(saved, through_s + shift_s + 1, bound, bp);
    return build_lift(bp, saved, differentials, bound, shift_s, shift_t, nullptr,
                      through_s, source_degree, digits, trace);
}

BPProductWorkspace::BPProductWorkspace(BP_Op& bp, const SavedBPResolution& saved,
                                       int last_source, int max_degree)
    : bp_(bp), saved_(saved), max_degree_(max_degree),
      differentials_(checked_differentials(saved, last_source + 1, max_degree, bp)) {
    for(int s = 0; s <= last_source; ++s)
        bases_.push_back(primitive_basis(bp_, saved_.cofree[s]));
}

BPSignedLift BPProductWorkspace::lift(int s, int t, const SparseVector& cocycle,
                                      int through_s, int source_degree, int digits) const {
    const auto coordinates = normalized_primitives(bp_, basis(s), t, cocycle, modulus_for_digits(digits), s);
    const auto multiplier = embed_coordinates(bp_, saved_.cofree.at(s), basis(s), t, coordinates);
    return build_lift(bp_, saved_, differentials_, max_degree_, s, t, &multiplier,
                      through_s, source_degree, digits, nullptr);
}

BPVector bp_embed_primitives(BP_Op& bp, const FreeBPCoMod& module,
                            int degree, const SparseVector& input) {
    const auto basis = primitive_basis(bp, module);
    const auto canonical = normalized_primitives(bp, basis, degree, input, Z3_modulus);
    return embed_coordinates(bp, module, basis, degree, canonical);
}

static SparseVector extract_coordinates(BP_Op& bp, const FreeBPCoMod& module, const primitive_data& basis,
                                        int degree, const BPVector& input, int digits) {
    const Z3 modulus = modulus_for_digits(digits);
    bp_check_raw_row(input, module, degree, bp);
    const auto projection = bp_project(input, module);
    SparseVector coordinates;
    for(const auto& term : projection.dataArray)
        for(const auto& monomial : term.coeficient.dataArray) {
            const auto found = basis.prim_index.find({term.ind,monomial.ind});
            if(found == basis.prim_index.end())
                throw std::invalid_argument("projected primitive coordinate is outside the saved basis");
            coordinates.push_back({found->second,monomial.coeficient});
        }
    coordinates = normalized_primitives(bp, basis, degree, coordinates, modulus);
    const auto reconstructed = embed_coordinates(bp, module, basis, degree, coordinates);
    check_equal(input, reconstructed, bp, modulus,
                "raw product fails primitive reconstruction from its counit coordinates");
    return coordinates;
}

SparseVector bp_extract_primitives(BP_Op& bp, const FreeBPCoMod& module,
                                   int degree, const BPVector& input, int digits) {
    return extract_coordinates(bp, module, primitive_basis(bp, module), degree, input, digits);
}

static BPEvaluatedLift evaluate_lift(BP_Op& bp, const SavedBPResolution& saved,
                                     const std::vector<BPRawMap>* differentials,
                                     const std::vector<primitive_data>* bases,
                                     const BPSignedLift& lift, int s, int t,
                                     const SparseVector& input) {
    const Z3 modulus = modulus_for_digits(lift.known_digits);
    if(s < 0 || s >= static_cast<int>(lift.squares.size()) ||
       s+1 >= static_cast<int>(lift.components.size()))
        throw std::invalid_argument("product evaluation needs the signed source square in the built lift");
    const int target_s = s + lift.shift_s;
    if(target_s < 0 || target_s >= static_cast<int>(saved.projections.size()))
        throw std::invalid_argument("product evaluation needs a stored target outgoing differential");
    if(t < 0 || t > lift.max_source_degree ||
       lift.shift_t < 0 || t > static_cast<int>(bp.maxDeg) - lift.shift_t)
        throw std::invalid_argument("product source degree is outside the built lift range");
    const primitive_data source_storage = bases ? primitive_data{} : primitive_basis(bp, saved.cofree.at(s));
    const auto& basis = bases ? bases->at(s) : source_storage;
    auto canonical = normalized_primitives(bp, basis, t, input, modulus, s);
    const auto raw_input = embed_coordinates(bp, saved.cofree[s], basis, t, canonical);
    const auto differential = [&](int k, const BPVector& row) {
        return differentials ? apply(differentials->at(k), row, bp) : raw_differential(saved, k, row, bp);
    };
    check_equal(differential(s,raw_input), {}, bp, modulus,
                "product input is not a primitive cycle at the requested precision");
    const auto raw_output = apply(lift.components.at(s), raw_input, bp);
    const int target_t = t + lift.shift_t;
    auto output = bases ? extract_coordinates(bp, saved.cofree[target_s], bases->at(target_s),
                                               target_t, raw_output, lift.known_digits)
                        : bp_extract_primitives(bp, saved.cofree[target_s], target_t, raw_output, lift.known_digits);
    check_equal(differential(target_s,raw_output), {}, bp, modulus,
                "product output is not a primitive cycle at the requested precision");
    return {s,t,target_s,target_t,lift.known_digits,std::move(canonical),std::move(output)};
}

BPEvaluatedLift evaluate_bp_lift(BP_Op& bp, const SavedBPResolution& saved,
                                 const BPSignedLift& lift, int s, int t, const SparseVector& input) {
    return evaluate_lift(bp, saved, nullptr, nullptr, lift, s, t, input);
}

BPEvaluatedLift BPProductWorkspace::evaluate(const BPSignedLift& lift, int s, int t,
                                             const SparseVector& input) const {
    return evaluate_lift(bp_, saved_, &differentials_, &bases_, lift, s, t, input);
}

} // namespace p3
