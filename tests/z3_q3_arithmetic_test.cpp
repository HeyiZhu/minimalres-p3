#include "Z3.h"
#include "Qp.h"

#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

constexpr uint64_t modulus = UINT64_C(12157665459056928801); // 3^40

void require(bool condition, const std::string& message){
	if(!condition)
		throw std::runtime_error(message);
}

template<typename Function>
void require_throws(Function action, const std::string& message){
	try{
		action();
	}
	catch(const std::exception&){
		return;
	}
	throw std::runtime_error(message);
}

uint64_t raw_word(const std::string& bytes){
	require(bytes.size() == sizeof(uint64_t), "serialized residue is not eight bytes");
	uint64_t result = 0;
	std::memcpy(&result, bytes.data(), sizeof(result));
	return result;
}

uint64_t power_of_three(unsigned exponent){
	uint64_t result = 1;
	for(unsigned i=0; i<exponent; ++i)
		result *= 3;
	return result;
}

void test_z3_ring(){
	Z3_Op op;

	require(op.unit(-1) == modulus-1, "unit(-1) is not the canonical negative residue");
	require(op.unit(-3) == modulus-3, "unit(-3) is not normalized");
	require(op.unit(std::numeric_limits<int>::min()) == modulus-UINT64_C(2147483648),
	        "unit(INT_MIN) overflowed while taking its magnitude");
	require(op.output(op.unit(-1)) == "-1", "negative Z3 output is not signed");
	require(op.output(modulus+17) == "17", "Z3 output does not normalize first");
	require(op.minus(0) == 0, "minus(0) is noncanonical");
	require(op.minus(modulus) == 0, "minus(noncanonical zero) is noncanonical");
	require(op.add(modulus-1,1) == 0, "addition failed at the modulus");
	require(op.add(modulus-1,modulus-1) == modulus-2, "overflow-safe addition failed");
	require(op.multiply(modulus-1,modulus-1) == 1, "large-residue multiplication failed");
	require(op.multiply(modulus+2,modulus+3) == 6, "multiplication did not normalize operands");
	require(op.lift(5) == 2, "F3 lift did not reduce modulo 3");

	std::mt19937_64 random(UINT64_C(0x33ad50f1c));
	for(unsigned sample=0; sample<10000; ++sample){
		const uint64_t a = random();
		const uint64_t b = random();
		const uint64_t an = a%modulus;
		const uint64_t bn = b%modulus;
		const uint64_t expected_sum = static_cast<uint64_t>(
			(static_cast<unsigned __int128>(an)+bn)%modulus);
		const uint64_t expected_product = static_cast<uint64_t>(
			(static_cast<unsigned __int128>(an)*bn)%modulus);
		require(op.add(a,b) == expected_sum, "full-width randomized addition failed");
		require(op.multiply(a,b) == expected_product, "full-width randomized multiplication failed");
		require(op.add(a,op.minus(a)) == 0, "randomized additive inverse failed");
		require(op.minus(op.minus(a)) == an, "double negation failed");
		if(sample < 1000 && an%3 != 0)
			require(op.multiply(an,op.inverse(an)) == 1, "full-width randomized inverse failed");
	}

	for(uint64_t value=1; value<300; ++value){
		if(value%3 != 0)
			require(op.multiply(value,op.inverse(value)) == 1, "inverse failed for a small unit");
	}
	for(uint64_t offset=1; offset<100; ++offset){
		const uint64_t value = modulus-offset;
		if(value%3 != 0)
			require(op.multiply(value,op.inverse(value)) == 1, "inverse failed near 3^40");
	}
	require_throws([&op](){ op.inverse(3); }, "inverse accepted a non-unit");

	require(op.power_p(39) == power_of_three(39), "3^39 overflowed");
	require(op.power_p(40) == 0, "3^40 is not zero in Z/3^40");
	require(op.valuation(op.power_p(39)) == 39, "valuation of 3^39 is wrong");
	require(op.divide(op.unit(-3),1) == op.unit(-1), "balanced division -3/3 failed");
	require(op.divide(op.multiply(op.unit(-7),op.power_p(5)),5) == op.unit(-7),
	        "balanced exact division lost the sign");
	require(op.divide(op.unit(27),3) == 1, "positive exact division failed");
	require_throws([&op](){ op.divide(1,1); }, "inexact division did not fail");
	require_throws([&op](){ op.divide(0,40); }, "division at exhausted precision did not fail");

	std::stringstream saved(std::ios::in | std::ios::out | std::ios::binary);
	op.save(modulus+5,saved);
	require(raw_word(saved.str()) == 5, "Z3 save wrote a noncanonical residue");
	saved.seekg(0);
	require(op.load(saved) == 5, "Z3 save/load round trip failed");

	const uint64_t raw_noncanonical_zero = modulus;
	std::string bytes(sizeof(raw_noncanonical_zero),'\0');
	std::memcpy(&bytes[0],&raw_noncanonical_zero,sizeof(raw_noncanonical_zero));
	std::stringstream loaded(bytes,std::ios::in | std::ios::binary);
	require(op.load(loaded) == 0, "Z3 load did not canonicalize an old noncanonical zero");
	std::stringstream truncated(std::ios::in | std::ios::binary);
	require_throws([&op,&truncated](){ op.load(truncated); },
	               "truncated Z3 serialization did not fail");
	for(unsigned size=1; size<8; ++size){
		std::stringstream short_stream(std::string(size,'\0'), std::ios::in | std::ios::binary);
		require_throws([&](){ op.load(short_stream); }, "partially truncated Z3 word accepted");
	}
	std::stringstream failed;
	failed.setstate(std::ios::badbit);
	require_throws([&](){ op.save(1,failed); }, "failed Z3 write was ignored");
}

void test_precision(){
	Z3_Op op;
	std::mt19937_64 random(314159);
	for(int n=0; n<40; ++n){
		const Z3 quotient_modulus = power_of_three(40-n);
		for(int sample=0; sample<100; ++sample){
			const Z3 a = random()%modulus;
			const Z3 x = op.multiply(a,op.power_p(n));
			const auto q = op.divide_with_precision(x,n);
			require(q.known_digits == 40-n, "division did not report lost digits");
			require(q.value%quotient_modulus == a%quotient_modulus, "quotient congruence failed");
			require(op.multiply(q.value,op.power_p(n)) == x, "quotient does not multiply back");
		}
	}
	// 0 and 3^39 become the same input after multiplying by 3. Division
	// cannot distinguish them, even though they differ modulo 3^40.
	require(op.multiply(op.power_p(39),3) == 0, "precision ambiguity example failed");
	auto q = op.divide_with_precision(0,1);
	require(q.value == 0 && q.known_digits == 39, "zero division overclaims precision");
	q = op.divide_with_precision(op.unit(-27),1,10);
	q = op.divide_with_precision(q.value,2,q.known_digits);
	require(q.value == op.unit(-1) && q.known_digits == 7, "successive precision loss failed");
	require_throws([&](){ op.divide_with_precision(0,7,7); }, "exhausted precision accepted");
	require_throws([&](){ op.divide_with_precision(0,0,41); }, "invalid precision accepted");
	require_throws([&](){ op.divide_with_precision(0,0,0); }, "zero precision accepted");
	require_throws([&](){ op.divide(0,-1); }, "negative division accepted");
	require_throws([&](){ op.power_p(-1); }, "negative power accepted");
	require(op.valuation(0) >= 40, "zero residue valuation must be unknown above cutoff");
}

void test_f3(){
	Fp_Op op(3);
	for(int n=-100; n<=100; ++n){
		const Fp x = op.unit(n);
		require(x < 3 && op.add(x,op.minus(x)) == 0, "F3 normalization or negation failed");
		if(x) require(op.multiply(x,op.inverse(x)) == 1, "F3 inverse failed");
	}
	require(op.unit(std::numeric_limits<int>::min()) == 1, "F3 INT_MIN failed");
	require_throws([&](){ op.inverse(0); }, "F3 zero inversion accepted");
	require_throws([&](){ op.inverse(3); }, "F3 noncanonical zero inversion accepted");
}

void test_q3_conversion_and_io(){
	Q3_int integral_op;

	require(integral_op.int_part(integral_op.unit(-1)) == modulus-1,
	        "Q3 negative unit did not normalize to a uint64 residue");
	require(integral_op.output(integral_op.unit(-1)) == "-1",
	        "Q3 signed output truncated or lost the sign");
	require(integral_op.output(integral_op.construct(-1,1)) == "-3",
	        "Q3 signed output failed for a negative multiple of 3");
	require(integral_op.int_part(integral_op.construct(1,39)) == power_of_three(39),
	        "Q3 conversion overflowed at 3^39");
	require(integral_op.int_part(integral_op.construct(1,40)) == 0,
	        "Q3 conversion did not reduce 3^40 to zero");
	require(integral_op.power_p_int(19) == 1162261467,
	        "small integer power of 3 is wrong");
	require_throws([&integral_op](){ integral_op.power_p_int(20); },
	               "overflowing power_p_int did not fail");

	std::stringstream eva(std::ios::in | std::ios::out | std::ios::binary);
	integral_op.save(integral_op.unit(-1),eva);
	require(raw_word(eva.str()) == modulus-1,
	        "Q3 integral save is not the canonical Eva uint64 residue");
	Z3_Op residue_op;
	require(residue_op.load(eva) == residue_op.unit(-1), "BP table Q3-to-Z3 serialization failed");

	Q3_Op rational_op;
	Qp negative = {num_type("-123456789012345678901234567890"),7};
	std::stringstream generic(std::ios::in | std::ios::out | std::ios::binary);
	rational_op.save(negative,generic);
	generic.seekg(0);
	Qp round_trip = rational_op.load(generic);
	require(round_trip.numerator == negative.numerator && round_trip.valuation == negative.valuation,
	        "generic Q3 sign/magnitude serialization failed");
	std::stringstream truncated(std::ios::in | std::ios::binary);
	require_throws([&rational_op,&truncated](){ rational_op.load(truncated); },
	               "truncated Q3 serialization did not fail");
	require(integral_op.int_part(integral_op.construct(3,-1)) == 1, "integral unnormalized Q3 rejected");
	require_throws([&](){ integral_op.int_part(integral_op.construct(1,-1)); }, "nonintegral Q3 accepted");
	for(const auto& n : {"0", "1", "-1", "256", "-256", "12157665459056928801", "-184467440737095516160000"}){
		Qp x = {num_type(n),-5};
		std::stringstream s(std::ios::in | std::ios::out | std::ios::binary);
		rational_op.save(x,s);
		auto y = rational_op.load(s);
		require(y.numerator == x.numerator && y.valuation == x.valuation, "Q3 signed round trip failed");
	}
	require_throws([&](){ rational_op.load_vector({3,1}); }, "invalid Q3 sign accepted");
	require_throws([&](){ rational_op.load_vector({1}); }, "missing Q3 magnitude accepted");
}

} // namespace

int main(){
	try{
		test_z3_ring();
		test_precision();
		test_f3();
		test_q3_conversion_and_io();
		std::cout << "z3_q3_arithmetic_test: PASS\n";
		return 0;
	}
	catch(const std::exception& error){
		std::cerr << "z3_q3_arithmetic_test: FAIL: " << error.what() << "\n";
		return 1;
	}
}
