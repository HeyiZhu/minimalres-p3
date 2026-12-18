#include "p3_bp_lift.h"
#include "p3_cli.h"

#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if(!condition) throw std::runtime_error(message);
}

} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 4,"usage: bp3_product_helpers_test RAW_DIR INTERNAL_DEGREE LENGTH");
        const int degree = p3_integer(argv[2],"internal degree",511);
        const int length = p3_integer(argv[3],"resolution length",39);
        require(degree >= 8 && length >= 1,"primitive helper test needs degree 8 and I^1");
        const std::string prefix = std::string(argv[1]) + "/" + std::to_string(degree) + "_";
        Z3_Op ring;
        matrix_mem<BP> etaL, r2l;
        matrix_mem<BPBP> delta;
        BP_Op bp(degree,&ring,&etaL,&delta,&r2l);
        matrix<BP>::moduleOper = &bp.BPMod_opers;
        matrix<BPBP>::moduleOper = &bp.BPBPMod_opers;
        bp.initialize(prefix+"etaL",prefix+"R2L",prefix+"delta");
        const p3::SavedBPResolution saved(bp,prefix,length);
        const auto& source = saved.cofree.at(1);
        if(degree == 36 && length >= 4) {
            // In this sphere fixture two raw rows have quotient x2. The
            // first such row precedes the complement row for x1.
            const auto& quotient = saved.quotients.at(3);
            auto& module = bp.BPMod_opers;
            const auto minus_x2 = module.minus(module.singleton(2, bp.unit(1)));
            for(matrix_index p : {4u, 10u})
                require(module.add(quotient.find(p), minus_x2).size() == 0,
                        "degree-36 fixture must contain both unit rows for x2");
            const auto& section = saved.quotient_sections.at(3);
            require(section.at(1) == 6 && section.at(2) == 10,
                    "quotient section must follow the ordered complementary rows");
            std::cout << "PASS ordered quotient section at (t bound 36, s=3)\n";
        }

        const auto primitive = p3::bp_expand_cogenerator(bp.etaR(bp.monomial(vars(1))),
                                                       source,0,8,bp);
        const auto coordinates = p3::bp_extract_primitives(bp,source,8,primitive,40);
        require(coordinates.size() == 1 && coordinates[0].index == 1 &&
                coordinates[0].coefficient == 1,"eta_R(v1)a has unexpected primitive coordinates");
        const auto roundtrip = p3::bp_embed_primitives(bp,source,8,coordinates);
        const auto reextracted = p3::bp_extract_primitives(bp,source,8,roundtrip,40);
        require(reextracted.size() == 1 && reextracted[0].index == 1 &&
                reextracted[0].coefficient == 1,"primitive coordinate roundtrip changed its value");

        // The counit of t1*a is zero. Extraction must reject it instead of
        // silently claiming that the raw vector is the zero primitive.
        const auto raw_position = source.position_of_gens.at(0) + bp.mon_index.mon_index.at(vars(1));
        const auto nonprimitive = bp.BPMod_opers.singleton(raw_position,bp.unit(1));
        require(p3::bp_project(nonprimitive,source).size() == 0,"nonprimitive example has nonzero counit");
        bool rejected = false;
        try {
            p3::bp_extract_primitives(bp,source,8,nonprimitive,40);
        } catch(const std::runtime_error& error) {
            rejected = std::string(error.what()).find("primitive reconstruction") != std::string::npos;
        }
        require(rejected,"nonprimitive t1*a was not rejected by reconstruction");

        bool wrong_degree = false;
        try {
            p3::bp_embed_primitives(bp,source,12,coordinates);
        } catch(const std::invalid_argument&) {
            wrong_degree = true;
        }
        require(wrong_degree,"primitive embedding accepted an incorrect bidegree");
        const auto lower = p3::bp_extract_primitives(bp,source,8,primitive,8);
        require(lower.size() == 1 && lower[0].coefficient == 1,
                "lower-precision primitive roundtrip failed");
        std::cout << "PASS primitive embedding, reconstruction, and nonprimitive rejection\n";
        return 0;
    } catch(const std::exception& error) {
        std::cerr << "bp3_product_helpers_test: " << error.what() << '\n';
        return 1;
    }
}
