//Z3.h
#pragma once
#include"algebra.h"
#include"Fp.h"
#include <cstdint>

// Elements of Z/3^40 are stored as canonical uint64_t residues in [0, 3^40).
// The raw 8-byte representation is also the format consumed by Eva's tables.
typedef uint64_t Z3;

constexpr Z3 Z3_modulus = UINT64_C(12157665459056928801);
constexpr int Z3_precision = 40;
// This is a congruence class modulo 3^known_digits, not a 40-digit answer.
struct Z3Quotient {
	Z3 value;
	int known_digits;
};

//the residue field
typedef Fp F3;

class Z3_Op : public virtual RingOp<Z3>{
public:
	//the constructor
	Z3_Op();
	
	//the charateristic of the residue field
	int prime();
	
	//the operations on F3
	Fp_Op F3_opers;
	
	//the valuation
	unsigned valuation(Z3);
	
	//n-th power of p
	Z3 power_p(int n);
	
	// Division loses n digits. The balanced representative is only a section;
	// it does not recover the missing digits. known_digits must be in [1,40].
	Z3Quotient divide_with_precision(const Z3&, int n, int known_digits = Z3_precision);
	// Legacy interface for existing spectral-sequence routines: discards the
	// precision metadata. New lifts/reducers must use divide_with_precision.
	Z3 divide(const Z3&, int n); 
	
	//lift from the residue field
	Z3 lift(F3);
    
	//addition
	Z3 add(const Z3&, const Z3&);
	Z3 add(Z3&&, Z3&&);
    
	//multiplication
	Z3 multiply(const Z3&, const Z3&);
    
	//the unit (accepts negative integers)
	Z3 unit(int);
    
	//check if it is zero modulo 3^40
	bool isZero(const Z3&);
	
	//the zero element
	Z3 zero();
	
	//negation
	Z3 minus(const Z3&);
    
	// Human-readable signed output and canonical raw-residue IO.
	string output(Z3);
	void save(const Z3&, std::iostream&);
	Z3 load(std::iostream&);
    
	//check if invertible
	bool invertible(const Z3&);
	//inverse of an invertible element
	Z3 inverse(const Z3&);
};
