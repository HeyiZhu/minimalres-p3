#include "BPcomplex.h"
#include "Boc.h"
#include "matrices_mem.h"
#include "p3_bp_saved.h"
#include "p3_cli.h"
#include "p3_local_reduce.h"
#include "p3_verification.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {

void require(bool condition, const std::string& message) {
    if(!condition) throw std::runtime_error(message);
}

p3::SparseVector copy_vector(const vectors<matrix_index,Z3>& vector) {
    p3::SparseVector result;
    for(const auto& term : vector.dataArray) result.push_back({term.ind, term.coeficient});
    return result;
}

p3::SparseVector read_primitive_row(p3::BPBinaryInput& input, unsigned target_rank) {
    const int32_t length = input.read<int32_t>();
    require(length >= 0, "negative primitive row length");
    input.count(static_cast<std::size_t>(length), sizeof(matrix_index)+sizeof(Z3));
    p3::SparseVector result;
    matrix_index previous = 0;
    for(int32_t i=0; i<length; ++i) {
        const matrix_index index = input.read<matrix_index>();
        require(index < target_rank, "primitive target index outside its module");
        require(i == 0 || index > previous, "primitive row indices are not strictly increasing");
        previous = index;
        const Z3 coefficient = input.read<Z3>();
        require(coefficient < Z3_modulus, "noncanonical primitive coefficient");
        result.push_back({index, coefficient});
    }
    return result;
}

bool equal_vectors(const p3::SparseVector& a, const p3::SparseVector& b) {
    if(a.size() != b.size()) return false;
    for(std::size_t i=0; i<a.size(); ++i)
        if(a[i].index != b[i].index || a[i].coefficient != b[i].coefficient) return false;
    return true;
}

std::string quoted(const std::string& text) {
    std::ostringstream out;
    out << '"';
    const char* hex = "0123456789abcdef";
    for(unsigned char ch : text) {
        if(ch == '"' || ch == '\\') out << '\\' << static_cast<char>(ch);
        else if(ch < 32) out << "\\u00" << hex[ch>>4] << hex[ch&15];
        else out << static_cast<char>(ch);
    }
    out << '"';
    return out.str();
}

void write_vector(std::ostream& out, const p3::SparseVector& vector, int digits) {
    const Z3 modulus = p3::modulus_for_digits(digits);
    out << '[';
    bool first = true;
    for(const auto& term : vector) {
        if(term.coefficient % modulus == 0) continue;
        if(!first) out << ',';
        first = false;
        out << "{\"index\":" << term.index << ",\"coefficient\":"
            << quoted(p3::balanced_coefficient(term.coefficient,digits)) << '}';
    }
    out << ']';
}

void write_check_fields(std::ostream& out, const p3::CycleCheck& check) {
    out << "\"status\":" << quoted(p3::status_name(check.status))
        << ",\"known_digits\":" << check.known_digits << ",\"cutoff\":";
    if(check.cutoff < 0) out << "null"; else out << check.cutoff;
    out << ",\"residual_min_valuation\":";
    if(check.residual_min_valuation < 0) out << "null"; else out << check.residual_min_valuation;
}

void write_check(std::ostream& out, const p3::CycleCheck& check) {
    out << '{';
    write_check_fields(out,check);
    out << ",\"residual\":";
    write_vector(out,check.residual,check.known_digits);
    out << '}';
}

void write_name(std::ostream& out, const cycle_name& name) {
    if(name.second < 0) { out << "null"; return; }
    out << "{\"filtration\":" << name.first.at(0)
        << ",\"gen_pos\":" << name.second << ",\"packed_name\":[";
    for(std::size_t i=0; i<name.first.size(); ++i) {
        if(i) out << ',';
        out << name.first[i];
    }
    out << "]}";
}

p3::SparseVector difference(const p3::SparseVector& a, const p3::SparseVector& b, int digits) {
    Z3_Op z;
    std::map<std::size_t,Z3> values;
    for(const auto& term : a) values[term.index] = z.add(values[term.index],term.coefficient);
    for(const auto& term : b) values[term.index] = z.add(values[term.index],z.minus(term.coefficient));
    p3::SparseVector result;
    const Z3 modulus = p3::modulus_for_digits(digits);
    for(const auto& term : values)
        if(term.second % modulus) result.push_back({term.first,term.second % modulus});
    return result;
}

template<class T, class Write>
void write_array(std::ostream& out, const std::vector<T>& values, Write write) {
    out << '[';
    for(std::size_t i=0; i<values.size(); ++i) {
        if(i) out << ',';
        write(values[i],i);
    }
    out << ']';
}

template<class T>
void write_numbers(std::ostream& out, const std::vector<T>& values) {
    write_array(out,values,[&](T value, std::size_t) { out << value; });
}

void write_coefficients(std::ostream& out, const std::vector<Z3>& coefficients, int digits) {
    write_array(out,coefficients,[&](Z3 coefficient, std::size_t) {
        out << quoted(p3::balanced_coefficient(coefficient,digits));
    });
}

void write_local_check(std::ostream& out, const p3::CycleCheck& check,
                       const std::vector<std::size_t>& targets) {
    out << '{';
    write_check_fields(out,check);
    out << ",\"residual\":";
    if(check.status == p3::CycleStatus::unknown_missing_differential) {
        out << "null";
    } else {
        std::vector<Z3> coefficients(targets.size());
        for(const auto& term : check.residual) {
            const auto position = std::lower_bound(targets.begin(),targets.end(),term.index);
            require(position != targets.end() && *position == term.index,
                    "cycle residual lies outside the local target basis");
            coefficients[position-targets.begin()] = term.coefficient;
        }
        write_coefficients(out,coefficients,check.known_digits);
    }
    out << '}';
}

void write_local_cycle_fields(std::ostream& out, const std::string& id,
                              const p3::LocalCycle& cycle, const p3::LocalBases& bases) {
    out << "\"id\":" << quoted(id) << ",\"cochain\":";
    write_coefficients(out,cycle.cochain,cycle.cycle_check.known_digits);
    out << ",\"cycle_check\":";
    write_local_check(out,cycle.cycle_check,bases.outgoing);
}

void write_presentation(std::ostream& out, const p3::LocalPresentation& p,
                        const p3::LocalBases& bases) {
    out << "{\"status\":" << quoted(p3::status_name(p.status))
        << ",\"input_digits\":" << p.input_digits << ",\"known_digits\":" << p.known_digits
        << ",\"cutoff\":";
    if(p.cutoff < 0) out << "null"; else out << p.cutoff;
    out << ",\"outgoing_pivot_valuations\":";
    write_numbers(out,p.outgoing_pivot_valuations);
    out << ",\"generators\":";
    write_array(out,p.generators,[&](const p3::LocalCycle& cycle, std::size_t i) {
        out << '{';
        write_local_cycle_fields(out,"z"+std::to_string(i),cycle,bases);
        out << '}';
    });
    out << ",\"relations\":";
    write_array(out,p.relations,[&](const p3::LocalRelation& relation, std::size_t) {
        out << "{\"coefficients\":";
        write_coefficients(out,relation.coefficients,relation.known_digits);
        out << ",\"preimage\":";
        write_coefficients(out,relation.preimage,relation.known_digits);
        out << ",\"residual\":";
        write_coefficients(out,relation.residual,relation.known_digits);
        out << ",\"known_digits\":" << relation.known_digits << '}';
    });
    out << ",\"cyclic_factors\":";
    write_array(out,p.cyclic_factors,[&](const p3::LocalFactor& factor, std::size_t i) {
        out << '{';
        write_local_cycle_fields(out,"g"+std::to_string(i),factor.cycle,bases);
        out << ",\"coordinates\":";
        write_coefficients(out,factor.coordinates,factor.known_digits);
        const int exponent = factor.annihilator_exponent;
        const char* status = exponent < 0 ? "no_visible_relation"
            : exponent == 0 ? "killed_by_boundary" : "order_mod_precision";
        out << ",\"status\":" << quoted(status) << ",\"annihilator_exponent\":";
        if(exponent < 0) out << "null"; else out << exponent;
        out << ",\"known_digits\":" << factor.known_digits << ",\"preimage\":";
        if(exponent < 0) out << "null";
        else write_coefficients(out,factor.preimage,factor.known_digits);
        out << '}';
    });
    out << ",\"seed_counts\":{\"cycle_basis\":" << p.cycle_seed_count
        << ",\"boundary_source_basis\":" << p.boundary_seed_count << "}}";
}

void write_reduction(std::ostream& out, const p3::LocalReduction& reduction,
                     const p3::LocalBases& bases) {
    out << "{\"status\":" << quoted(p3::status_name(reduction.status))
        << ",\"input_digits\":" << reduction.input_digits
        << ",\"known_digits\":" << reduction.known_digits << ",\"cycle_check\":";
    write_local_check(out,reduction.cycle_check,bases.outgoing);
    out << ",\"input\":";
    write_coefficients(out,reduction.input,reduction.input_digits);
    if(reduction.identity_verified) {
        out << ",\"coordinates\":";
        write_coefficients(out,reduction.coordinates,reduction.known_digits);
        out << ",\"normal_coordinates\":";
        write_array(out,reduction.normal_coordinates,[&](Z3 value, std::size_t) {
            out << quoted(std::to_string(value));
        });
        out << ",\"preimage\":";
        write_coefficients(out,reduction.preimage,reduction.known_digits);
        out << ",\"residual\":";
        write_coefficients(out,reduction.residual,reduction.known_digits);
    } else {
        out << ",\"coordinates\":null,\"normal_coordinates\":null,\"preimage\":null,\"residual\":null";
    }
    out << ",\"identity_verified\":" << (reduction.identity_verified ? "true" : "false") << '}';
}

std::string query_token(std::istream& input, const char* name) {
    std::string token;
    require(bool(input >> token),std::string("missing reduction query ")+name);
    return token;
}

std::size_t query_count(std::istream& input, const char* name) {
    const auto token = query_token(input,name);
    require(token.find_first_not_of("0123456789") == std::string::npos,
            std::string("invalid reduction query ")+name);
    const auto value = std::stoull(token);
    require(value <= std::numeric_limits<std::size_t>::max(),
            std::string("reduction query ")+name+" is too large");
    return static_cast<std::size_t>(value);
}

Z3 query_coefficient(const std::string& token, Z3_Op& z) {
    const bool negative = token.front() == '-';
    const std::size_t start = negative || token.front() == '+' ? 1 : 0;
    require(start < token.size() && token.find_first_not_of("0123456789",start) == std::string::npos,
            "invalid signed decimal reduction query coefficient");
    Z3 value = 0;
    for(std::size_t i=start; i<token.size(); ++i)
        value = z.add(z.multiply(value,10),static_cast<Z3>(token[i]-'0'));
    return negative ? z.minus(value) : value;
}

p3::SparseVector read_query_vector(std::istream& input) {
    const auto term_count = query_count(input,"term count");
    std::map<std::size_t,Z3> terms;
    Z3_Op z;
    for(std::size_t i=0; i<term_count; ++i) {
        const auto index = query_count(input,"primitive index");
        const auto coefficient = query_coefficient(query_token(input,"coefficient"),z);
        terms[index] = z.add(terms[index],coefficient);
    }
    p3::SparseVector result;
    for(const auto& term : terms) result.push_back({term.first,term.second});
    return result;
}

void write_local_queries(std::ostream& out, const std::string& path,
                         const p3::BoundedPrimitiveComplex& complex,
                         std::vector<Boc_table>& bockstein) {
    std::ifstream input(path);
    require(bool(input),"cannot open reduction queries: "+path);
    const auto count = query_count(input,"count");
    out << "{\"queries\":[";
    for(std::size_t i=0; i<count; ++i) {
        const int s = p3_integer(query_token(input,"s").c_str(),"query s",complex.bounds.resolution_length);
        const int t = p3_integer(query_token(input,"t").c_str(),"query t",complex.bounds.max_internal_degree);
        const std::string digit_token = query_token(input,"digits");
        const int digits = digit_token == "-1" ? -1
            : p3_integer(digit_token.c_str(),"query known digits",complex.bounds.known_digits);
        const auto vectors = query_count(input,"vector count");
        std::vector<p3::SparseVector> cycle_candidates;
        std::vector<p3::LocalBoundaryCandidate> boundary_candidates;
        auto& table = bockstein[s];
        for(const auto& entry : table) {
            if(table.degree(entry.cycle) != t) continue;
            if(table.tagged(entry)) {
                boundary_candidates.push_back({copy_vector(entry.full_tag),copy_vector(entry.full_cycle)});
            } else {
                cycle_candidates.push_back(copy_vector(entry.full_cycle));
            }
        }
        const p3::LocalReducer reducer(complex,s,t,digits,cycle_candidates,boundary_candidates);
        const auto& bases = reducer.bases();
        if(i) out << ',';
        out << "{\"s\":" << s << ",\"t\":" << t << ",\"bases\":{\"incoming\":";
        write_numbers(out,bases.incoming);
        out << ",\"current\":";
        write_numbers(out,bases.current);
        out << ",\"outgoing\":";
        write_numbers(out,bases.outgoing);
        out << "},\"presentation\":";
        write_presentation(out,reducer.presentation(),bases);
        out << ",\"reductions\":[";
        for(std::size_t j=0; j<vectors; ++j) {
            if(j) out << ',';
            write_reduction(out,reducer.reduce(read_query_vector(input)),bases);
        }
        out << "]}";
    }
    std::string extra;
    require(!(input >> extra),"extra data after the expected reduction queries");
    require(input.eof() && !input.bad(),"failed to read reduction queries: "+path);
    out << "]}\n";
}

void write_json_file(const std::string& path, const std::string& json) {
    std::ofstream file(path);
    require(bool(file),"cannot open JSON output: " + path);
    file << json;
    file.close();
    require(bool(file),"failed to write JSON output: " + path);
}

} // namespace

int main(int argc, char** argv) {
    try {
        require(argc >= 5, "usage: bp3_inspect INTERNAL_DEGREE LENGTH --output PATH [--known-digits N] [--bockstein-cutoff C] [--report-s-max S] [--reduce-queries PATH]");
        const int degree = p3_integer(argv[1],"INTERNAL_DEGREE",511);
        const int length = p3_integer(argv[2],"LENGTH",39);
        int digits = 40, cutoff = -1, report = length;
        std::string output_path, queries_path;
        for(int i=3; i<argc; i+=2) {
            require(i+1 < argc,"missing option value");
            const std::string option = argv[i];
            if(option == "--output") output_path = argv[i+1];
            else if(option == "--known-digits") digits = p3_integer(argv[i+1],"known digits",40);
            else if(option == "--bockstein-cutoff") cutoff = p3_integer(argv[i+1],"Bockstein cutoff",39);
            else if(option == "--report-s-max") report = p3_integer(argv[i+1],"report s maximum",39);
            else if(option == "--reduce-queries") {
                queries_path = argv[i+1];
                require(!queries_path.empty(),"--reduce-queries requires a file path");
            }
            else throw std::invalid_argument("unknown option: " + option);
        }
        require(!output_path.empty(),"--output is required");
        const p3::Bounds bounds(degree,length,digits,cutoff,report);
        const std::string prefix = std::string(argv[1])+"_";
        for(const auto& suffix : {"etaL","R2L","delta","BPgens","BPres","BPcpx"})
            p3_require_file(prefix+suffix);

        Z3_Op z;
        matrix_mem<BP> etaL, r2l;
        matrix_mem<BPBP> delta;
        BP_Op bp(degree,&z,&etaL,&delta,&r2l);
        matrix<BP>::moduleOper = &bp.BPMod_opers;
        matrix<BPBP>::moduleOper = &bp.BPBPMod_opers;
        matrix<Z3>::moduleOper = &bp.Z3Mod_opers;
        bp.initialize(prefix+"etaL",prefix+"R2L",prefix+"delta");
        primitive_data::set_oper(&bp);
        algNov_table::set_op(&bp);

        const auto layout = p3::read_bp_layout(bp,prefix+"BPgens",length);
        const auto& cofree = layout.cofree;
        BPComplex native;
        native.Prims.resize(length+1);
        native.Maps.resize(length+1);
        std::vector<matrix_mem<Z3>> maps(length+1);
        std::vector<std::vector<int>> degrees(length+1);
        std::vector<p3::Differential> differentials(length+1);
        for(int s=0; s<=length; ++s) {
            // primitive_maker accepts a mutable reference, but does not mutate
            // the module. Keep its legacy API outside the verification core.
            FreeBPCoMod module = cofree[s];
            native.Prims[s] = primitive_data::primitive_maker(module,&bp.mon_index);
            degrees[s] = native.Prims[s].gen_deg;
            native.Maps[s] = &maps[s];
        }
        p3::BPBinaryInput resolution(prefix+"BPres"), saved(prefix+"BPcpx");
        matrix_mem<BP> source_map, images;
        for(int i=1; i<=length; ++i) {
            p3::read_bp_matrix(resolution,source_map,cofree[i-1].total_rank,cofree[i].generators.rank,degree);
            BPComplex::make_prim_map(native.Prims[i-1],native.Prims[i],&source_map,&images,&maps[i]);
            const uint32_t rows = saved.read<uint32_t>();
            require(rows == native.Prims[i-1].size(),"saved primitive source rank mismatch");
            differentials[i-1].available = true;
            differentials[i-1].rows.resize(rows);
            for(uint32_t row=0; row<rows; ++row) {
                const p3::SparseVector loaded = read_primitive_row(saved,native.Prims[i].size());
                const p3::SparseVector reconstructed = copy_vector(maps[i].find(row));
                require(equal_vectors(loaded,reconstructed),"saved primitive map differs from cofree reconstruction");
                differentials[i-1].rows[row] = loaded;
            }
        }
        resolution.end();
        saved.end();
        const p3::BoundedPrimitiveComplex complex(bounds,std::move(degrees),std::move(differentials));
        const p3::ChainCheck chain = complex.verify_chain();
        require(chain.verified,"primitive d^2 is nonzero at the requested coefficient precision");

        // Rebuild filtered tables in memory with the requested budgets. Never
        // overwrite the native legacy tables generated by mr_BP.
        std::vector<Boc_table> bockstein(length+1);
        for(int s=0; s<=length; ++s) {
            bockstein[s].Pcyc = &native.Prims[s];
            bockstein[s].Ptag = s ? &native.Prims[s-1] : nullptr;
        }
        for(int i=1; i<=length; ++i)
            bockstein[i].make_table(bounds.cutoff_for_source(i-1),native.Maps[i],bockstein[i-1]);

        std::ostringstream out;
        if(!queries_path.empty()) {
            write_local_queries(out,queries_path,complex,bockstein);
            write_json_file(output_path,out.str());
            std::cout << "bp3_inspect: PASS; local reductions; output=" << output_path << '\n';
            return 0;
        }
        out << "{\n\"schema_version\":1,\"prime\":3,\"storage_digits\":40,"
            << "\"storage_modulus\":\"" << Z3_modulus << "\","
            << "\"scope\":\"bounded modular complex and filtered Bockstein records; not an Ext classification or exactness certificate\","
            << "\"table_arithmetic\":\"native Z/3^40 arithmetic; exported coefficients and checks projected to requested known_digits\",\n"
            << "\"bounds\":{\"max_internal_degree\":" << degree
            << ",\"resolution_length\":" << length << ",\"report_s_max\":" << report
            << ",\"known_digits\":" << digits << ",\"bockstein_cutoff_mode\":"
            << quoted(cutoff < 0 ? "legacy" : "constant") << ",\"bockstein_cutoffs\":[";
        for(int s=0; s<length; ++s) { if(s) out << ','; out << bounds.cutoff_for_source(s); }
        out << "]},\n\"verification\":{\"saved_maps_match_reconstruction\":true,\"chain_check\":{"
            << "\"status\":\"verified_modulo\",\"rows_checked\":" << chain.rows_checked
            << ",\"compositions_checked\":" << chain.compositions_checked
            << ",\"known_digits\":" << digits << "}},\n\"cochains\":[";
        for(int s=0; s<=length; ++s) {
            if(s) out << ',';
            out << "{\"s\":" << s << ",\"differential_available\":" << (s<length ? "true" : "false")
                << ",\"cofree_cogenerators\":[";
            for(std::size_t j=0; j<cofree[s].generators.degree.size(); ++j) {
                if(j) out << ',';
                out << "{\"gen_pos\":" << j << ",\"internal_t\":" << cofree[s].generators.degree[j]
                    << ",\"raw_position\":" << cofree[s].position_of_gens[j] << '}';
            }
            out << "],\"basis\":[";
            for(std::size_t j=0; j<native.Prims[s].size(); ++j) {
                if(j) out << ',';
                const prim_entry& primitive = native.Prims[s][j];
                out << "{\"index\":" << j << ",\"internal_t\":" << native.Prims[s].gen_deg[j]
                    << ",\"stem\":" << native.Prims[s].gen_deg[j]-s << ",\"label\":" << quoted(primitive.output())
                    << ",\"gen_pos\":" << primitive.gen_pos << ",\"monomial_exponents\":[";
                const auto exponents = unpack(primitive.coeficient);
                for(std::size_t k=0; k<exponents.size(); ++k) { if(k) out << ','; out << exponents[k]; }
                out << "],\"cycle_check\":";
                write_check(out,complex.verify_cycle(s,{{j,z.unit(1)}}));
                out << '}';
            }
            out << "]}";
        }
        out << "],\n\"differentials\":[";
        for(int s=0; s<length; ++s) {
            if(s) out << ',';
            out << "{\"source_s\":" << s << ",\"target_s\":" << s+1 << ",\"rows\":[";
            for(std::size_t j=0; j<complex.differentials[s].rows.size(); ++j) {
                if(j) out << ',';
                out << "{\"source_index\":" << j << ",\"terms\":";
                write_vector(out,complex.differentials[s].rows[j],digits);
                out << '}';
            }
            out << "]}";
        }
        out << "],\n\"bockstein_tables\":[";
        for(int s=0; s<=length; ++s) {
            if(s) out << ',';
            out << "{\"s\":" << s << ",\"entries\":[";
            for(std::size_t j=0; j<bockstein[s].size(); ++j) {
                if(j) out << ',';
                auto& entry = bockstein[s][j];
                const bool tagged = bockstein[s].tagged(entry);
                const auto full_cycle = copy_vector(entry.full_cycle);
                const auto full_tag = copy_vector(entry.full_tag);
                out << "{\"entry_index\":" << j << ",\"kind\":" << quoted(tagged ? "tagged" : "untagged")
                    << ",\"internal_t\":" << bockstein[s].degree(entry.cycle)
                    << ",\"cycle_name\":";
                write_name(out,entry.cycle);
                out << ",\"tag_name\":";
                write_name(out,entry.tag);
                out << ",\"diff_length\":";
                if(tagged) out << bockstein[s].diff_length(entry); else out << "null";
                out << ",\"full_tag\":";
                write_vector(out,full_tag,digits);
                out << ",\"full_cycle\":";
                write_vector(out,full_cycle,digits);
                out << ",\"cycle_check\":";
                write_check(out,complex.verify_cycle(s,full_cycle));
                out << ",\"witness_check\":";
                if(tagged) {
                    require(s > 0,"tagged entry has no source module");
                    const auto residual = difference(complex.apply(s-1,full_tag),full_cycle,digits);
                    require(residual.empty(),"Bockstein record's preimage does not map to its boundary");
                    out << "{\"status\":\"verified_modulo\",\"known_digits\":" << digits << ",\"residual\":[]}";
                } else out << "null";
                out << '}';
            }
            out << "]}";
        }
        out << "]\n}\n";
        write_json_file(output_path,out.str());
        std::cout << "bp3_inspect: PASS; rows=" << chain.rows_checked << "; d2_rows="
                  << chain.compositions_checked << "; known_digits=" << digits << "; output=" << output_path << '\n';
        return 0;
    } catch(const std::exception& error) {
        std::cerr << "bp3_inspect: " << error.what() << '\n';
        return 1;
    }
}
