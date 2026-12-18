//Qp.cpp
#include"Qp.h"
#include<iostream>
#include<sstream>
#include<fstream>
#include<limits>
#include<stdexcept>

namespace {

constexpr uint64_t q3_modulus = UINT64_C(12157665459056928801); // 3^40
constexpr uint64_t q3_half_modulus = q3_modulus / 2;

const num_type& q3_modulus_big(){
	static const num_type value("12157665459056928801");
	return value;
}

uint64_t export_uint64(const num_type& value){
	if(value < 0 || mpz_sizeinbase(value.get_mpz_t(),2) > 64)
		throw std::overflow_error("integer does not fit in uint64_t");
	uint64_t result = 0;
	size_t words_written = 0;
	mpz_export(&result, &words_written, -1, sizeof(result), 0, 0, value.get_mpz_t());
	if(words_written > 1)
		throw std::overflow_error("integer does not fit in uint64_t");
	return result;
}

} // namespace

//the i-th power of p
num_type Qp_Op::power_p(unsigned i){
	num_type res = 1;
	for(unsigned k=0;k<i;++k)
		res = safe_mult(res,prime());
	return res;
}

//i-th power of p
int Qp_Op::power_p_int(unsigned i){
	int res = 1;
	for(unsigned k=0;k<i;++k){
		if(res > std::numeric_limits<int>::max()/prime())
			throw std::overflow_error("power of p does not fit in int");
		res = res*prime();
	}
	return res;
}

//addition of the numerator
num_type Qp_Op::safe_add(num_type x, num_type y){
    return x+y;
}

//multiplication for the numerator
num_type Qp_Op::safe_mult(num_type x, num_type y) {
    return x*y;
}

//subtract the power of p's
void Qp_Op::simplify(Qp &x) {
	//convention for 0
	if(x.numerator==0) {
		x.valuation = 0;
		return;
	}

	//return when the numerator is not divisible by p
	if(x.numerator % ((num_type)prime()) != (num_type)0) return;

	//divide by p
	x.numerator /= (num_type) prime();
	++x.valuation;

	simplify(x);
}

//output
string Qp_Op::output(Qp x) { 
    std::ostringstream fr;
    fr << x.numerator;
    return fr.str() + "(" + std::to_string(x.valuation) + ")"; 
}

//additions
Qp Qp_Op::add(Qp const &x, Qp const &y){
	//we need to make the denominators equal before addition
	if(x.valuation<y.valuation)
		return {safe_add(x.numerator, safe_mult(y.numerator,power_p(y.valuation-x.valuation))), x.valuation};
	
	if(x.valuation>y.valuation)
		return {safe_add(y.numerator, safe_mult(x.numerator,power_p(x.valuation-y.valuation))), y.valuation};
	
	//if the denominators are already equal
	Qp z = {safe_add(x.numerator,y.numerator), x.valuation};
	//check if the numerator is divisible by p
	simplify(z);
	return z;
}

//addition
Qp Qp_Op::add(Qp &&x, Qp &&y){
	return add(x,y); }

//zero elememnt
Qp Qp_Op::zero() {
	return {(num_type)0,0}; }
	
//check if equal to zero
bool Qp_Op::isZero(Qp const &x){
	return x.numerator==(num_type)0; }
	
//the negative
Qp Qp_Op::minus(Qp const &x){
	return {-x.numerator, x.valuation}; }

//multiplication
Qp Qp_Op::multiply(Qp const &x, Qp const &y){
	return {safe_mult(x.numerator,y.numerator), (int16_t)(x.valuation+y.valuation)}; }

//unit map
Qp Qp_Op::unit(int x){
	Qp result = {(num_type)x,0};
	simplify(result);
	return result;
}

//check if an element is invertible
bool Qp_Op::invertible(Qp const &x){
	return !isZero(x); }

//the inverse operation is not needed in this project
Qp Qp_Op::inverse(Qp const &)
{
	throw std::logic_error("Qp_Op::inverse is not implemented");
}

//IO operations
void Qp_Op::save(Qp const &x, std::iostream& writer){
	//transform the numerator
	auto vr = save2vector(x.numerator);
	//write the valuation
	writer.write((char*)&x.valuation,2);
	//write the numerator
	if(vr.size() > static_cast<size_t>(std::numeric_limits<int16_t>::max()))
		throw std::overflow_error("serialized Qp numerator is too large");
	int16_t l = vr.size();
	writer.write((char*)&l,2);
	writer.write((char*)vr.data(),l);
}

//IO operations
Qp Qp_Op::load(std::iostream& reader){
	Qp result;
	//read the valuation
	reader.read((char*)&result.valuation,2);
	//read the numerator
	int16_t l = 0;
	reader.read((char*)&l,2);
	if(!reader)
		throw std::runtime_error("failed to read serialized Qp header");
	if(l <= 0)
		throw std::runtime_error("invalid serialized Qp numerator length");
	std::vector<unsigned char> vr(l);
	reader.read((char*)vr.data(),l);
	if(!reader)
		throw std::runtime_error("failed to read serialized Qp numerator");
	//transform the numerator
	result.numerator = load_vector(vr);
	return result;
}

//the characteristic of the residue field for Q3
int Q3_Op::prime(){
	return 3;}

//the constructor
Qp Qp_Op::construct(int num, int16_t val){ 
	return {(num_type)num,val}; }

//transform an element into an interger
uint64_t Qp_Op::int_part(Qp x){
	simplify(x);
	if(x.valuation<0){
		throw std::domain_error("Q3 residue conversion requires an integral value");
	}
	num_type ip = x.numerator * power_p(x.valuation);
	// Reduce to the canonical residue in [0,3^40).
	ip %= q3_modulus_big();
	if(ip<0) ip += q3_modulus_big();
	
	return export_uint64(ip);
}

//transform the numerator to a sign byte followed by little-endian magnitude
std::vector<unsigned char> Qp_Op::save2vector(num_type x){
	std::vector<unsigned char> result;
	if(x==0){
		result.push_back(0);
		return result;
	}
	
	//save the sign
	if(x>0){
		result.push_back(1);
	}
	else{
		result.push_back(2);
		x = -x;
	}
	
	//save the 256-adic expression
	while(x!=0){
		result.push_back(static_cast<unsigned char>(mpz_fdiv_ui(x.get_mpz_t(),256)));
		x/=256;
	}
	
	return result;
}

//transform a char* into the numerator
num_type Qp_Op::load_vector(std::vector<unsigned char> const &rv){
	if(rv.empty() || rv[0] > 2)
		throw std::runtime_error("invalid serialized Qp sign byte");
	if(rv[0] == 0){
		if(rv.size() != 1)
			throw std::runtime_error("invalid serialized zero Qp numerator");
		return 0;
	}
	if(rv.size() < 2 || rv.back() == 0)
		throw std::runtime_error("invalid serialized Qp magnitude");

	num_type res=0;
	
	num_type vl = 1;
	for(int i=1;i<(int)rv.size();++i){
		res += vl*(num_type)rv[i];
		vl *= 256;
	}
    
	//check the signe
	if(rv[0]==2)
		res=-res;
	return res;
}

void Qp_int::save(Qp const &x, std::iostream& writer){
	const uint64_t residue = this->int_part(x);
	writer.write(reinterpret_cast<const char*>(&residue), sizeof(residue));
}

string Q3_int::output(Qp x){
	const uint64_t residue = this->int_part(x);
	if(residue <= q3_half_modulus)
		return std::to_string(residue);
	return "-" + std::to_string(q3_modulus-residue);
}
