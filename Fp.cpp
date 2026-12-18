//Fp.cpp
#include "Fp.h"
#include <stdexcept>

//constructor
Fp_Op::Fp_Op(int p) : prime(p){
	std::cout << "Fp operations initialized with p=" << prime << "\n" << std::flush;
}
    
//addition
Fp Fp_Op::add(const Fp& x, const Fp& y){ 
	return (x+y)%prime; }

//addition
Fp Fp_Op::add(Fp&& x, Fp&& y){
	return (x+y)%prime; }
    
//multiplication
	Fp Fp_Op::multiply(const Fp& x, const Fp& y){ 
		return (x*y)%prime; }
    
//uint from integers
Fp Fp_Op::unit(int n){ 
	int residue = n % prime;
	if(residue < 0) residue += prime;
	return static_cast<Fp>(residue);
}

//check if it is zero
bool Fp_Op::isZero(const Fp& x){
	return x%prime==0;}
	
//the zero element
	Fp Fp_Op::zero(){ 
		return 0; }
		
//the negation
Fp Fp_Op::minus(const Fp& x){ 
	if(isZero(x)) 
		return 0; 
	else 
		return prime - (x%prime); 
}
    
//output into string
string Fp_Op::output(Fp x){ 
	return std::to_string(x); }
	
//save to stream
void Fp_Op::save(const Fp& x, std::iostream& writer){ 
	writer.write((char*)&x, sizeof(Fp)); }

//load from stream 
Fp Fp_Op::load(std::iostream& reader){ 
	Fp res; 
	reader.read((char*)&res,sizeof(Fp)); 
	return res; 
}
    
//check if invertibel
bool Fp_Op::invertible(const Fp& x){ 
	return !isZero(x); }

//inverse of a nonzero residue by the extended Euclidean algorithm
Fp Fp_Op::inverse(const Fp& x){
	int new_r = unit(static_cast<int>(x));
	if(new_r == 0)
		throw std::domain_error("cannot invert zero in Fp");
	int r = prime;
	int t = 0;
	int new_t = 1;
	while(new_r != 0){
		int quotient = r / new_r;
		int next_t = t - quotient * new_t;
		t = new_t;
		new_t = next_t;
		int next_r = r - quotient * new_r;
		r = new_r;
		new_r = next_r;
	}
	if(r != 1)
		throw std::domain_error("nonunit in Fp");
	return unit(t);
}
