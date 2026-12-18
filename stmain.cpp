//stmain.cpp
#include"steenrod_init.h"
#include<iostream>
#include"p3_cli.h"

int main(int argc, char** argv){
	if(argc != 3){
		std::cerr << "usage: mr_st MAX_DEGREE RESOLUTION_LENGTH\n";
		return 2;
	}
	string filename = argv[1];
	filename += "_";
	
	try{
	int maxdeg = p3_integer(argv[1], "MAX_DEGREE (internal t)", 511);
	int length = p3_integer(argv[2], "RESOLUTION_LENGTH", 40);
	
	SteenrodInit st(3,maxdeg, length, filename + "steenrod_coaction.data");
	
//	std::cout<<st.steenrod_oper.delta_table->output();
	
	st.resolve(filename);
	st.saveResolutionTables(filename + "ResTables");
	st.save_gens(filename + "gens_data");
	
	std::cout << st.steenrod_oper.output_resolution(filename+"gens",length);
	
	return 0;
	}
	catch(const std::exception& error){
		std::cerr << "mr_st: " << error.what() << "\n";
		return 1;
	}
}
