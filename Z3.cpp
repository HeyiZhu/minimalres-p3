//Z3.cpp
#include"Z3.h"
#include <stdexcept>

namespace {

constexpr uint64_t modulus = Z3_modulus;
constexpr uint64_t sqrt_modulus = UINT64_C(3486784401);       // 3^20
constexpr uint64_t half_modulus = modulus / 2;
constexpr int precision = Z3_precision;

Z3 normalize(Z3 x){
	return x % modulus;
}

Z3 from_signed(int64_t x){
	if(x >= 0)
		return static_cast<Z3>(x) % modulus;

	// Avoid negating INT64_MIN directly.
	uint64_t magnitude = static_cast<uint64_t>(-(x + 1)) + 1;
	magnitude %= modulus;
	return magnitude == 0 ? 0 : modulus - magnitude;
}

int64_t balanced_lift(Z3 x){
	const uint64_t residue = normalize(x);
	if(residue <= half_modulus)
		return static_cast<int64_t>(residue);
	return -static_cast<int64_t>(modulus - residue);
}

} // namespace

//the constructor
Z3_Op::Z3_Op() : F3_opers(3) {}

//the residual characteristic
int Z3_Op::prime(){ return 3; }

//addition
Z3 Z3_Op::add(const Z3& a, const Z3& b){
	const uint64_t x = normalize(a);
	const uint64_t y = normalize(b);
	// x+y may exceed uint64_t, but x-(modulus-y) cannot overflow.
	return x >= modulus - y ? x - (modulus - y) : x + y;
}

//addition
Z3 Z3_Op::add(Z3&& a, Z3&& b){
	return add(a,b);
}

//multiplication
Z3 Z3_Op::multiply(const Z3& x, const Z3& y){
	// Write x = x0 + 3^20 x1, y = y0 + 3^20 y1. Then
	// x y = x0 y0 + 3^20 x0 y1 + 3^20 x1 y0 (mod 3^40), and x0 y0 < 3^40 < 2^64.
	const uint64_t xn = normalize(x);
	const uint64_t yn = normalize(y);
	const uint64_t x0 = xn % sqrt_modulus;
	const uint64_t x1 = xn / sqrt_modulus;
	const uint64_t y0 = yn % sqrt_modulus;
	const uint64_t y1 = yn / sqrt_modulus;
	// To calculate 3^20 x0 y1 mod 3^40, just need to know x0, y1 mod 3^20.
	const uint64_t x0y1 = x0 * y1; // the product is < 3^40, so no overflow
	const uint64_t y0x1 = y0 * x1; // the product is < 3^40, so no overflow
	return add(add(x0*y0, sqrt_modulus * (x0y1 % sqrt_modulus)),
	           sqrt_modulus * (y0x1 % sqrt_modulus));
}

//unit
Z3 Z3_Op::unit(int x){ return from_signed(static_cast<int64_t>(x)); }

//check if zero
bool Z3_Op::isZero(const Z3& x){ return normalize(x) == 0; }

//the zero element
Z3 Z3_Op::zero(){ return 0; }

//negation
Z3 Z3_Op::minus(const Z3& x){
	const uint64_t residue = normalize(x);
	return residue == 0 ? 0 : modulus - residue;
}

//output using the balanced signed representative
string Z3_Op::output(Z3 x){
	return std::to_string(balanced_lift(x));
}

//write a canonical Eva-compatible 8-byte residue
void Z3_Op::save(const Z3& x, std::iostream& writer){
	const uint64_t residue = normalize(x);
	writer.write(reinterpret_cast<const char*>(&residue), sizeof(residue));
	if(!writer)
		throw std::runtime_error("failed to write an eight-byte Z3 residue");
}

//load and canonicalize an Eva-compatible 8-byte residue
Z3 Z3_Op::load(std::iostream& reader){
	Z3 result = 0;
	reader.read(reinterpret_cast<char*>(&result), sizeof(result));
	if(!reader)
		throw std::runtime_error("failed to read an eight-byte Z3 residue");
	return normalize(result);
}

//if invertible
bool Z3_Op::invertible(const Z3& x){ return normalize(x) % prime() != 0; }

//the inverse, using Newton iteration u <- u(2-xu)
Z3 Z3_Op::inverse(const Z3& x){
	const Z3 residue = normalize(x);
	if(!invertible(residue))
		throw std::domain_error("tried to invert a non-unit in Z/3^40");

	Z3 u = residue % 3; // 1 and 2 are their own inverses modulo 3
	for(int i=0; i<6; ++i)
		u = multiply(u, add(unit(2), minus(multiply(residue,u))));
	return normalize(u);
}

//the 3-adic valuation
unsigned Z3_Op::valuation(Z3 x){
	//convention for valuation of 0
	static constexpr int max_val = 35536;
	Z3 residue = normalize(x);
	if(residue == 0) return max_val;

	unsigned result = 0;
	while(residue % prime() == 0){
		residue /= prime();
		++result;
	}
	return result;
}

//p^n
Z3 Z3_Op::power_p(int n){
	if(n < 0)
		throw std::invalid_argument("negative exponent in Z3_Op::power_p");
	if(n >= precision)
		return zero();

	Z3 result = unit(1);
	for(int i=0; i<n; ++i)
		result *= static_cast<Z3>(prime());
	return result;
}

// Divide a residue class; choosing a balanced section cannot restore precision.
Z3Quotient Z3_Op::divide_with_precision(const Z3& x, int n, int known_digits){
	if(known_digits < 1 || known_digits > precision)
		throw std::invalid_argument("known Z3 precision must be between 1 and 40");
	if(n < 0)
		throw std::invalid_argument("negative exponent in Z3_Op::divide");
	if(n >= known_digits)
		throw std::out_of_range("division exhausts known Z3 precision");

	const Z3 input_modulus = known_digits == precision ? modulus : power_p(known_digits);
	const Z3 residue = x % input_modulus;
	const int64_t dividend = residue <= input_modulus/2
		? static_cast<int64_t>(residue) : -static_cast<int64_t>(input_modulus-residue);
	const int64_t divisor = static_cast<int64_t>(power_p(n));
	if(dividend % divisor != 0)
		throw std::domain_error("element is not divisible by the requested power of 3");
	return {from_signed(dividend/divisor), known_digits-n};
}

Z3 Z3_Op::divide(const Z3& x, int n){
	return divide_with_precision(x,n).value;
}

//lift from residue field
Z3 Z3_Op::lift(F3 x){
	return static_cast<Z3>(x % prime());
}
