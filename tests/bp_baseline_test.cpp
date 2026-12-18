#include "BPcomplex.h"
#include "matrices_mem.h"
#include "p3_cli.h"
#include <iostream>
#include <sstream>
#include <stdexcept>

void require(bool condition, const std::string& message){
	if(!condition) throw std::runtime_error(message);
}

template<class Action> void require_throws(Action action, const std::string& message){
	try { action(); } catch(const std::exception&) { return; }
	throw std::runtime_error(message);
}

int main(int argc, char** argv){
	try {
		require(argc == 3, "usage: bp_baseline_test INTERNAL_DEGREE LENGTH (inside fresh run directory)");
		const int degree = p3_integer(argv[1], "degree", 511);
		const int length = p3_integer(argv[2], "length", 39);
		require(degree >= 4 && length >= 2, "baseline requires degree >= 4 and length >= 2");
		const std::string prefix = std::string(argv[1]) + "_";
		Z3_Op z;
		matrix_mem<BP> etaL, r2l;
		matrix_mem<BPBP> delta;
		BP_Op bp(degree, &z, &etaL, &delta, &r2l);
		matrix<BP>::moduleOper = &bp.BPMod_opers;
		matrix<BPBP>::moduleOper = &bp.BPBPMod_opers;
		matrix<Z3>::moduleOper = &bp.Z3Mod_opers;
		bp.initialize(prefix+"etaL", prefix+"R2L", prefix+"delta");
		primitive_data::set_oper(&bp);
		require(sizeof(exponent) == 4 && xnDeg(1) == 4 && xnDeg(2) == 16, "wrong p=3 degree/packing profile");
		for(auto e : bp.mon_index.mon_array)
			require(pack(unpack(e)) == e && total_deg(e) <= degree, "monomial cutoff/packing failed");

		// The storage convention has right v's outside and t's inside.
		auto v1 = bp.monomial(vars(1));
		auto right = bp.etaR(v1);
		auto left = bp.etaL(v1);
		auto three_t1 = bp.BPBP_opers.constant(bp.monomial(vars(1),z.unit(3)));
		auto difference = bp.BPBP_opers.add(right,bp.BPBP_opers.minus(left));
		require(bp.BPBP_opers.isZero(bp.BPBP_opers.add(difference,bp.BPBP_opers.minus(three_t1))),
		        "etaR(v1)-etaL(v1) != 3 t1");
		// In the underlying left-BP module, etaR(v1) has a t1 component.
		auto primitive = bp.algebroid2vector(right,0);
		require(primitive.size() == 2, "etaR(v1) was incorrectly treated as an isolated cogenerator");
		require_throws([&](){ bp.vector2algebroid(primitive); }, "unimplemented BP conversion returned a value");
		for(const auto& pivot : {bp.zero(), bp.unit(3), bp.monomial(vars(1))})
			require_throws([&](){ bp.inverse(pivot); }, "nonunit polynomial pivot accepted");
		require(bp.isZero(bp.add(bp.multiply(bp.unit(-2),bp.inverse(bp.unit(-2))),bp.unit(-1))),
		        "unit polynomial pivot inversion failed");

		// Reconstruct primitive maps from saved cofree resolution, then compare
		// to the independently saved primitive matrices before checking d^2.
		std::vector<matrix_mem<Z3>> maps(length+1);
		matrix_mem<BP> scratch, images;
		BPComplex complex;
		complex.load(length,prefix+"BPgens",prefix+"BPres",&scratch,&images,
		             [&](int s)->matrix<Z3>* { return &maps[s]; });
		std::fstream saved(prefix+"BPcpx", std::ios::in | std::ios::binary);
		require(bool(saved), "missing saved primitive matrices");
		unsigned rows_checked = 0, nonzero_rows = 0, compositions_checked = 0;
		for(int s=1; s<=length; ++s){
			matrix_mem<Z3> loaded;
			loaded.load(saved);
			require(bool(saved) && loaded.equal(maps[s]), "saved primitive map differs from reconstruction");
			require(maps[s].rank == complex.Prims[s-1].size(), "source rank mismatch");
			for(unsigned i=0; i<maps[s].rank; ++i){
				auto row = maps[s].find(i);
				++rows_checked;
				if(row.size()) ++nonzero_rows;
				for(const auto& term : row.dataArray){
					require(term.ind < complex.Prims[s].size(), "target index outside cutoff");
					require(term.coeficient < Z3_modulus, "noncanonical matrix coefficient");
					require(complex.Prims[s-1].gen_deg[i] == complex.Prims[s].gen_deg[term.ind],
					        "differential changes internal degree");
				}
				if(s < length){
					require(bp.Z3Mod_opers.isZero(maps[s+1].maps_to(row)), "primitive d^2 is nonzero modulo 3^40");
					++compositions_checked;
				}
			}
		}
		require(saved.peek() == std::char_traits<char>::eof(), "extra primitive matrices in saved file");
		require(nonzero_rows > 0 && compositions_checked > 0, "vacuous chain check");
		require(maps[1].find(0).size() == 0, "sphere unit is not a cycle");
		const auto v1pos = complex.Prims[0].prim_index.at({0,vars(1)});
		const auto dv1 = maps[1].find(v1pos);
		require(dv1.size() == 1 && z.valuation(dv1.dataArray[0].coeficient) == 1,
		        "degree-four differential is not 3 times a unit");
		require(maps[2].find(dv1.dataArray[0].ind).size() == 0, "degree-four filtration-one generator is not a cycle");
		std::cout << "bp_baseline_test: PASS; rows=" << rows_checked << "; nonzero_rows=" << nonzero_rows
		          << "; d2_rows=" << compositions_checked << "; modulus=3^40\n";
		return 0;
	} catch(const std::exception& e){
		std::cerr << "bp_baseline_test: FAIL: " << e.what() << "\n";
		return 1;
	}
}
