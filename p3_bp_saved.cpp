#include "p3_bp_saved.h"

#include <fstream>
#include <iterator>
#include <utility>

namespace p3 {
namespace {

void require(bool condition, const std::string& message) {
    if(!condition) throw std::runtime_error(message);
}

void require_homogeneous(const matrix_mem<BP>& map,
                         const std::vector<int>& source, const std::vector<int>& target,
                         const std::string& label) {
    for(unsigned i = 0; i < map.rank; ++i) {
        const auto row = map.find(i);
        for(const auto& entry : row.dataArray) {
            for(const auto& term : entry.coeficient.dataArray) {
                if(term.coeficient && total_deg(term.ind) + target.at(entry.ind) != source.at(i))
                    throw std::runtime_error(label + " is not homogeneous at row " + std::to_string(i));
            }
        }
    }
}

bool is_unit_singleton(const vectors<matrix_index,BP>& row) {
    if(row.size() != 1) return false;
    const auto& coefficient = row.dataArray.front().coeficient;
    return coefficient.size() == 1 && coefficient.dataArray.front().ind == 0
        && coefficient.dataArray.front().coeficient == 1;
}

} // namespace

BPBinaryInput::BPBinaryInput(const std::string& path) : name_(path) {
    std::ifstream file(path, std::ios::binary);
    require(bool(file), "missing input: " + path);
    bytes_.assign(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    require(!file.bad(), "failed to read input: " + path);
}

void BPBinaryInput::count(std::size_t number, std::size_t bytes_per_element) const {
    require(number <= remaining()/bytes_per_element, "invalid count or truncated input: " + name_);
}

void BPBinaryInput::end() const {
    require(remaining() == 0, "extra data after expected records: " + name_);
}

SavedBPLayout read_bp_layout(const BP_Op& bp, const std::string& filename, int length) {
    require(length >= 0 && length <= 39, "saved BP resolution length must be in 0..39");
    const int degree = bp.mon_index.max_degree;
    BPBinaryInput input(filename);
    SavedBPLayout layout;
    layout.cofree.resize(length+1);
    layout.raw_degrees.resize(length+1);
    for(int s = 0; s <= length; ++s) {
        const int32_t model_rank = input.read<int32_t>();
        require(model_rank >= 0, "negative modeled rank in " + filename);
        layout.modeled_ranks.push_back(static_cast<unsigned>(model_rank));
        FreeBPCoMod& module = layout.cofree[s];
        module.total_rank = input.read<int32_t>();
        require(module.total_rank >= 0, "negative cofree module rank in " + filename);
        const uint32_t rank = input.read<uint32_t>();
        input.count(rank, sizeof(int32_t));
        module.generators.rank = rank;
        module.generators.degree.resize(rank);
        for(uint32_t i = 0; i < rank; ++i) {
            const int d = input.read<int32_t>();
            require(d >= 0 && d <= degree, "cofree cogenerator degree outside the internal bound");
            module.generators.degree[i] = d;
        }
        const uint32_t positions = input.read<uint32_t>();
        require(positions == rank, "cofree generator/position count mismatch");
        input.count(positions, sizeof(uint32_t));
        module.position_of_gens.resize(positions);
        for(uint32_t i = 0; i < positions; ++i) {
            const uint32_t p = input.read<uint32_t>();
            require(p < static_cast<unsigned>(module.total_rank), "cofree position outside its module");
            require(i == 0 || p > module.position_of_gens[i-1], "cofree positions are not strictly increasing");
            module.position_of_gens[i] = p;
        }
        require(rank > 0 || module.total_rank == 0, "nonempty cofree module without cogenerators");

        // Check each summand before using findPos or expanding coactions.
        std::size_t expected_raw_rank = 0;
        for(std::size_t j = 0; j < module.generators.degree.size(); ++j) {
            require(module.position_of_gens[j] == expected_raw_rank,
                    "cofree positions do not match truncated summand ranks");
            const int generator_degree = module.generators.degree[j];
            const auto count = bp.mon_index.ranksBelow.at(degree - generator_degree);
            require(expected_raw_rank + count <= static_cast<std::size_t>(module.total_rank),
                    "truncated summand extends beyond cofree rank");
            for(unsigned k = 0; k < count; ++k)
                layout.raw_degrees[s].push_back(generator_degree + total_deg(bp.mon_index.mon_array.at(k)));
            expected_raw_rank += count;
        }
        require(expected_raw_rank == static_cast<std::size_t>(module.total_rank),
                "cofree raw rank does not match its truncated summands");
    }
    const int32_t terminal_rank = input.read<int32_t>();
    require(terminal_rank >= 0, "negative terminal modeled rank in " + filename);
    layout.modeled_ranks.push_back(static_cast<unsigned>(terminal_rank));
    input.end();
    return layout;
}

void read_bp_matrix(BPBinaryInput& input, matrix_mem<BP>& result,
                    unsigned source_rank, unsigned target_rank, int degree) {
    const uint32_t rank = input.read<uint32_t>();
    require(rank == source_rank, "resolution matrix source rank mismatch");
    input.count(rank, sizeof(int32_t));
    result.set_rank(rank);
    for(uint32_t row=0; row<rank; ++row) {
        const int32_t length = input.read<int32_t>();
        require(length >= 0, "negative resolution row length");
        input.count(static_cast<std::size_t>(length), 8);
        vectors<matrix_index,BP> vector;
        matrix_index previous = 0;
        for(int32_t i=0; i<length; ++i) {
            const matrix_index index = input.read<matrix_index>();
            require(index < target_rank, "resolution target index outside its module");
            require(i == 0 || index > previous, "resolution row indices are not strictly increasing");
            previous = index;
            const int32_t terms = input.read<int32_t>();
            require(terms >= 0, "negative BP polynomial term count");
            input.count(static_cast<std::size_t>(terms), sizeof(exponent)+sizeof(Z3));
            BP polynomial;
            exponent previous_exponent = 0;
            for(int32_t j=0; j<terms; ++j) {
                const exponent e = input.read<exponent>();
                require(pack(unpack(e)) == e && total_deg(e) <= degree,
                        "BP polynomial monomial lies outside packed/internal bounds");
                require(j == 0 || e > previous_exponent, "BP polynomial exponents are not strictly increasing");
                previous_exponent = e;
                const Z3 coefficient = input.read<Z3>();
                require(coefficient < Z3_modulus, "noncanonical BP polynomial coefficient");
                polynomial.push({e, coefficient});
            }
            vector.push({index, std::move(polynomial)});
        }
        result.insert(row, vector);
    }
}

SavedBPResolution::SavedBPResolution(BP_Op& bp, const std::string& prefix, int length) {
    const int degree = bp.mon_index.max_degree;
    auto layout = read_bp_layout(bp, prefix+"BPgens", length);
    cofree = std::move(layout.cofree);
    raw_degrees = std::move(layout.raw_degrees);
    const auto& ranks = layout.modeled_ranks;
    require(ranks[0] == 1, "expected a rank-one initial sphere model");

    projections.resize(length);
    injections.resize(length+1);
    quotients.resize(length+1);
    quotient_sections.resize(length+1);
    modeled_degrees.resize(length+2);
    modeled_degrees[0] = {0};

    for(int s = 0; s <= length; ++s) {
        const auto raw_rank = static_cast<unsigned>(cofree[s].total_rank);
        require(ranks[s] <= raw_rank && ranks[s+1] == raw_rank-ranks[s],
                "modeled split ranks disagree with cofree rank at level " + std::to_string(s));
        BPBinaryInput split(prefix+"BPmaps"+std::to_string(s));
        read_bp_matrix(split, injections[s], ranks[s], raw_rank, degree);
        read_bp_matrix(split, quotients[s], raw_rank, ranks[s+1], degree);
        split.end();

        auto& section = quotient_sections[s];
        auto& quotient_degrees = modeled_degrees[s+1];
        section.reserve(ranks[s+1]);
        quotient_degrees.reserve(ranks[s+1]);
        // quot_index numbers the complementary raw positions in increasing
        // order. An eliminated row can also project to a unit singleton, so
        // the first singleton for each x separately need not be a section
        // of the full differential. The lift checks d(section[x]) = i(x).
        for(unsigned p = 0; p < raw_rank && section.size() < ranks[s+1]; ++p) {
            const auto row = quotients[s].find(p);
            if(is_unit_singleton(row) && row.dataArray.front().ind == section.size()) {
                section.push_back(p);
                quotient_degrees.push_back(raw_degrees[s][p]);
            }
        }
        require(section.size() == ranks[s+1], "missing ordered unit quotient section at level " + std::to_string(s));
        require_homogeneous(injections[s], modeled_degrees[s], raw_degrees[s],
                            "saved injection at level " + std::to_string(s));
        require_homogeneous(quotients[s], raw_degrees[s], quotient_degrees,
                            "saved quotient at level " + std::to_string(s));
    }

    BPBinaryInput resolution(prefix+"BPres");
    for(int s = 0; s < length; ++s) {
        read_bp_matrix(resolution, projections[s], cofree[s].total_rank,
                       cofree[s+1].generators.rank, degree);
        require_homogeneous(projections[s], raw_degrees[s], cofree[s+1].generators.degree,
                            "saved differential projection at level " + std::to_string(s));
    }
    resolution.end();
}

} // namespace p3
