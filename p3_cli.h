#pragma once
#include <fstream>
#include <stdexcept>
#include <string>

// All p=3 degrees here are full internal degrees, |v_i|=|t_i|=2(3^i-1).
// v1^128 and v2^32 overflow the current packed digits at degree 512.
inline int p3_integer(const char* text, const char* name, int maximum){
	const std::string value(text);
	if(value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
		throw std::invalid_argument(std::string(name) + " must be a nonnegative decimal integer");
	const auto result = std::stoul(value);
	if(result > static_cast<unsigned>(maximum))
		throw std::out_of_range(std::string(name) + " must be at most " + std::to_string(maximum));
	return static_cast<int>(result);
}

inline void p3_require_file(const std::string& name){
	std::ifstream file(name, std::ios::binary);
	if(!file) throw std::runtime_error("missing input: " + name);
}
