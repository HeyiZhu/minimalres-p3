#include "p3_verification.h"
#include <iostream>
#include <stdexcept>

namespace {
void require(bool condition, const char* message) {
    if(!condition) throw std::runtime_error(message);
}
template<class F> void throws(F action, const char* message) {
    try { action(); } catch(const std::exception&) { return; }
    throw std::runtime_error(message);
}

p3::BoundedPrimitiveComplex example(int cutoff = 2) {
    Z3_Op z;
    std::vector<std::vector<int>> degrees = {{12},{12,12},{12}};
    std::vector<p3::Differential> maps(3);
    maps[0].available = true;
    maps[0].rows = {{{0,z.unit(9)},{1,z.unit(27)}}};
    maps[1].available = true;
    maps[1].rows = {{{0,z.unit(9)}},{{0,z.unit(-3)}}};
    return p3::BoundedPrimitiveComplex(p3::Bounds(12,2,40,cutoff),degrees,maps);
}
}

int main() {
    try {
        Z3_Op z;
        const auto complex = example();
        const auto pseudo = complex.verify_cycle(1,{{0,z.unit(1)},{1,z.unit(-6)}});
        require(pseudo.status == p3::CycleStatus::truncated_noncycle,"tail above cutoff was called a cycle");
        require(pseudo.residual.size() == 1 && pseudo.residual[0].coefficient == 27
                && pseudo.residual_min_valuation == 3,"lost the full residual");
        require(pseudo.known_digits == 40 && pseudo.cutoff == 2,"lost verification bounds");
        require(complex.verify_cycle(1,{{0,z.unit(1)},{1,z.unit(3)}}).status
                == p3::CycleStatus::cycle_mod_precision,"genuine small cycle failed");
        require(example(3).verify_cycle(1,{{0,z.unit(1)},{1,z.unit(-6)}}).status
                == p3::CycleStatus::noncycle,"cutoff did not change the truncation status");
        const auto low = complex.verify_cycle(1,{{0,z.unit(1)},{1,z.unit(-6)}},3);
        require(low.status == p3::CycleStatus::cycle_mod_precision && low.known_digits == 3,
                "zero modulo 27 was not marked with its reduced precision");
        require(complex.verify_cycle(2,{{0,z.unit(1)}}).status
                == p3::CycleStatus::unknown_missing_differential,"top-degree missing map was called zero");
        require(complex.verify_cycle(2,{}).status == p3::CycleStatus::unknown_missing_differential,
                "missing map must remain explicit even for an empty input");
        throws([&](){ complex.verify_cycle(1,{{99,0}}); },"zero coefficient concealed an invalid index");
        throws([&](){ complex.verify_cycle(1,{{0,Z3_modulus}}); },"invalid coefficient accepted");
        throws([&](){ complex.verify_cycle(3,{}); },"invalid cohomological degree accepted");
        throws([&](){ complex.verify_cycle(1,{},41); },"invented coefficient precision accepted");
        throws([&](){ complex.verify_cycle(1,{},-2); },"invalid negative precision accepted");
        throws([&](){ complex.apply(2,{{0,1}}); },"applied an unavailable outgoing map");
        require(complex.verify_chain().verified && complex.verify_chain().compositions_checked == 1,
                "small chain complex failed");

        // The only source has a genuine later differential. No choice of sign
        // makes it a cycle, even though it survives the requested table cutoff.
        std::vector<p3::Differential> late_maps(2);
        late_maps[0].available = true;
        late_maps[0].rows = {{{0,z.unit(27)}}};
        p3::BoundedPrimitiveComplex late(p3::Bounds(12,1,40,2),{{12},{12}},late_maps);
        require(late.verify_cycle(0,{{0,1}}).status == p3::CycleStatus::truncated_noncycle,
                "later differential was ignored");

        // Mixed internal degrees and malformed matrices are rejected at their
        // source, rather than disappearing after projection to a lower precision.
        auto mixed_degrees = complex.degrees;
        mixed_degrees[1][1] = 8;
        auto mixed_maps = complex.differentials;
        mixed_maps[0].rows[0].clear();
        mixed_maps[1].rows[1].clear();
        p3::BoundedPrimitiveComplex mixed(complex.bounds,mixed_degrees,mixed_maps);
        throws([&](){ mixed.verify_cycle(1,{{0,1},{1,0}}); },"mixed-degree cochain accepted");
        throws([&](){ p3::BoundedPrimitiveComplex bad(complex.bounds,mixed_degrees,complex.differentials); },
               "degree-changing differential accepted");
        auto nonchain_maps = complex.differentials;
        nonchain_maps[1].rows[1] = {{0,z.unit(-2)}};
        p3::BoundedPrimitiveComplex nonchain(complex.bounds,complex.degrees,nonchain_maps);
        require(!nonchain.verify_chain().verified,"nonzero d^2 was suppressed by a cutoff");

        throws([](){ p3::Bounds bad(512,2); },"bad internal-degree bound accepted");
        throws([](){ p3::Bounds bad(12,40); },"bad resolution bound accepted");
        throws([](){ p3::Bounds bad(12,2,0); },"zero digits accepted");
        throws([](){ p3::Bounds bad(12,4,3); },"legacy cutoff beyond precision accepted");
        throws([](){ p3::Bounds bad(12,2,3,3); },"cutoff reaching coefficient precision accepted");
        throws([](){ p3::Bounds bad(12,2,40,2,3); },"report outside saved resolution accepted");
        throws([](){ p3::Bounds bad(12,2,40,2,-2); },"invalid negative report bound accepted");
        require(p3::Bounds(12,4).cutoff_for_source(1) == 2,"legacy L-s-1 cutoff mismatch");
        require(p3::Bounds(12,8,40,2).cutoff_for_source(1) == 2,"explicit cutoff still tied to resolution length");
        require(p3::balanced_coefficient(z.unit(-3),40) == "-3"
                && p3::balanced_coefficient(z.unit(-3),3) == "-3","coefficient projection/sign mismatch");
        require(z.divide_with_precision(z.unit(9),2).known_digits == 38,"division precision not retained");
        std::cout << "p3_verification_test: PASS\n";
        return 0;
    } catch(const std::exception& error) {
        std::cerr << "p3_verification_test: FAIL: " << error.what() << '\n';
        return 1;
    }
}
