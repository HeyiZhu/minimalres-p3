#pragma once

#include "BP.h"
#include "matrices_mem.h"
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace p3 {

// Native run files have the same byte order as the generating host.
// Read and bound-check each record before constructing legacy BP matrices.
class BPBinaryInput {
public:
    explicit BPBinaryInput(const std::string& path);

    template<class T> T read() {
        if(remaining() < sizeof(T))
            throw std::runtime_error("truncated input: " + name_);
        T value;
        std::memcpy(&value, bytes_.data() + position_, sizeof(T));
        position_ += sizeof(T);
        return value;
    }

    void count(std::size_t number, std::size_t bytes_per_element) const;
    void end() const;

private:
    std::size_t remaining() const { return bytes_.size() - position_; }

    std::vector<unsigned char> bytes_;
    std::size_t position_ = 0;
    std::string name_;
};

struct SavedBPLayout {
    std::vector<FreeBPCoMod> cofree;
    std::vector<std::vector<int>> raw_degrees;
    std::vector<unsigned> modeled_ranks; // X^0 through X^(L+1).
};

SavedBPLayout read_bp_layout(const BP_Op& bp, const std::string& filename, int length);

void read_bp_matrix(BPBinaryInput& input, matrix_mem<BP>& result,
                    unsigned source_rank, unsigned target_rank, int degree);

struct SavedBPResolution {
    // BP operations and their structure tables are initialized by the caller.
    SavedBPResolution(BP_Op& bp, const std::string& prefix, int length);

    std::vector<FreeBPCoMod> cofree;
    std::vector<std::vector<int>> raw_degrees;
    std::vector<std::vector<int>> modeled_degrees;
    std::vector<matrix_mem<BP>> projections; // I^s -> cogenerators of I^(s+1).
    std::vector<matrix_mem<BP>> injections;  // X^s -> I^s.
    std::vector<matrix_mem<BP>> quotients;   // I^s -> X^(s+1).

    // q_s maps each listed raw basis position to the corresponding unit
    // basis vector of X^(s+1).
    std::vector<std::vector<matrix_index>> quotient_sections;
};

} // namespace p3
