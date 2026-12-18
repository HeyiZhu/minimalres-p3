#pragma once

#include "p3_bp_cofree.h"
#include "p3_bp_saved.h"
#include "p3_verification.h"
#include "BPcomplex.h"

#include <iosfwd>
#include <map>

namespace p3 {

enum class BPSphereClass { unit, alpha1 };
using BPRawMap = std::map<matrix_index, BPVector>;

struct BPChainSquare {
    std::size_t rows_checked = 0;
    std::size_t nonzero_rows = 0;
};

struct BPSignedLift {
    int shift_s, shift_t, max_source_degree, known_digits;
    BPVector cocycle;
    // Each component is indexed by raw source position. Positions above the
    // checked internal degree are absent.
    std::vector<BPRawMap> components;
    std::vector<BPChainSquare> squares;
};

// Check squares for k=0..through_s. This requires one additional component
// and its target term in the stored resolution. Throws on a failed check.
BPSignedLift build_bp_lift(BP_Op& bp, const SavedBPResolution& saved,
                           BPSphereClass cls, int through_s, int source_degree,
                           int known_digits, std::ostream* trace = nullptr);

// Primitive indices use the same cogenerator/monomial ordering as BPComplex.
// Extraction checks primitivity by reembedding the counit coordinates and
// comparing with the complete raw vector modulo the requested precision.
BPVector bp_embed_primitives(BP_Op& bp, const FreeBPCoMod& module,
                            int internal_degree, const SparseVector& input);
SparseVector bp_extract_primitives(BP_Op& bp, const FreeBPCoMod& module,
                                   int internal_degree, const BPVector& input,
                                   int known_digits);

struct BPEvaluatedLift {
    int source_s, source_t, target_s, target_t, known_digits;
    SparseVector input, output;
};

// A range of products shares the reconstructed and checked resolution maps.
// last_source is the largest filtration whose outgoing differential is needed.
class BPProductWorkspace {
    BP_Op& bp_;
    const SavedBPResolution& saved_;
    int max_degree_;
    std::vector<BPRawMap> differentials_;
    std::vector<primitive_data> bases_;
public:
    BPProductWorkspace(BP_Op& bp, const SavedBPResolution& saved,
                       int last_source, int max_degree);
    BPSignedLift lift(int s, int t, const SparseVector& cocycle,
                      int through_s, int source_degree, int digits) const;
    BPEvaluatedLift evaluate(const BPSignedLift& lift, int s, int t,
                             const SparseVector& input) const;
    const primitive_data& basis(int s) const { return bases_.at(s); }
};

// Evaluate a previously checked lift on a primitive cycle. The source square
// must have been checked and the source degree must lie in the built range.
// Both source and target raw cycle equations are freshly verified.
BPEvaluatedLift evaluate_bp_lift(BP_Op& bp, const SavedBPResolution& saved,
                                const BPSignedLift& lift, int s, int t,
                                const SparseVector& input);

} // namespace p3
