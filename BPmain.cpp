//BPmain.cpp
#include"BP.h"
#include"BP_init.h"
#include<cstring>
#include<iostream>
#include<string>
#include"p3_cli.h"

int main(int argc, char** argv){
	if(argc < 3 || argc > 4){
		std::cerr << "usage: mr_BP MAX_DEGREE RESOLUTION_LENGTH [--products]\n";
		return 2;
	}
	try{
	int max_degree = p3_integer(argv[1], "MAX_DEGREE (internal t)", 511);
	int resolution_length = p3_integer(argv[2], "RESOLUTION_LENGTH", 39);
	bool compute_products = argc == 4 && std::string(argv[3]) == "--products";
	if(argc == 4 && !compute_products){
		std::cerr << "unknown option: " << argv[3] << "\n";
		return 2;
	}
	//initialize the monomial index
	monomial_index mon_index(max_degree);
	
	string filename = argv[1];
	string filename0 = filename + "_";
	filename += "_BP";
	for(const auto& suffix : {"etaL", "R2L", "delta", "gens_data", "BPtables"})
		p3_require_file(filename0 + suffix);
	
	//construct the operators for BP
	BPInit BPoper(max_degree, resolution_length, filename0 + "etaL", filename0 + "R2L", filename0 + "delta", filename);
	
	//load the resolution table for BP/I
//	BPoper.loadResolutionTables(filename0 + "ResTables");
	//load the generators
	BPoper.load_gens(filename0 + "gens_data");
	
	std::cout << "starting resolution..." << std::flush;
	//do the resolution
	BPoper.resolve();
	
	//construct the resolution
	BPoper.resolution();
	
	//compute algebraic Novikov
	BPoper.make_algNov();
	
	//compute Bocstein table
	BPoper.make_Boc();
	
	// Existing named-product formulas are opt-in and are not general Yoneda lifts.
	if(compute_products){
		BPoper.mult_table();
		BPoper.mult_theta(resolution_length);
	}
	
	return 0;
	}
	catch(const std::exception& error){
		std::cerr << "mr_BP: " << error.what() << "\n";
		return 1;
	}
}
