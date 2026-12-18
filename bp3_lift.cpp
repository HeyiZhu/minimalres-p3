#include "p3_bp_lift.h"
#include "p3_cli.h"
#include "BPcomplex.h"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

namespace {

Z3 decimal_coefficient(const std::string& value) {
    std::size_t start = 0;
    bool negative = false;
    if(!value.empty() && (value[0] == '+' || value[0] == '-')) {
        negative = value[0] == '-';
        start = 1;
    }
    if(start == value.size())
        throw std::invalid_argument("primitive coefficient must be a signed decimal integer");
    Z3_Op ring;
    Z3 result = 0;
    for(std::size_t i = start; i < value.size(); ++i) {
        if(value[i] < '0' || value[i] > '9')
            throw std::invalid_argument("primitive coefficient must be a signed decimal integer");
        result = ring.add(ring.multiply(result,10), static_cast<Z3>(value[i]-'0'));
    }
    return negative ? ring.minus(result) : result;
}

p3::SparseTerm parse_term(const std::string& value) {
    const auto separator = value.find('=');
    if(separator == std::string::npos)
        throw std::invalid_argument("expected --term INDEX=SIGNED_INTEGER");
    const auto index = value.substr(0,separator);
    return {static_cast<std::size_t>(p3_integer(index.c_str(), "primitive index",
                                              std::numeric_limits<int>::max())),
            decimal_coefficient(value.substr(separator+1))};
}

void write_bidegree(std::ostream& out, int s, int t) {
    out << "{\"s\":" << s << ",\"t\":" << t << ",\"stem\":" << t-s << '}';
}

void write_sparse(std::ostream& out, const p3::SparseVector& vector, int digits,
                  const primitive_data& basis) {
    if(vector.empty()) {
        out << "[]";
        return;
    }
    out << '[';
    for(std::size_t i = 0; i < vector.size(); ++i) {
        if(i) out << ',';
        // The native basis printer uses only variable names, numbers, powers and brackets.
        out << "{\"index\":" << vector[i].index << ",\"label\":\"" << basis.at(vector[i].index).output()
            << "\",\"coefficient\":\""
            << p3::balanced_coefficient(vector[i].coefficient,digits) << "\"}";
    }
    out << ']';
}

std::string evaluation_json(const p3::BPEvaluatedLift& value,
                            const p3::BPSignedLift& lift, const char* operation,
                            const p3::SavedBPResolution& saved, monomial_index& monomials,
                            const p3::SparseVector* multiplier = nullptr,
                            const p3::BPProductWorkspace* workspace = nullptr) {
    std::ostringstream out;
    const auto sparse = [&](int s, const p3::SparseVector& terms) {
        if(workspace) write_sparse(out, terms, value.known_digits, workspace->basis(s));
        else write_sparse(out, terms, value.known_digits, primitive_data::primitive_maker(saved.cofree.at(s), &monomials));
    };
    out << "{\"schema_version\":1,\"prime\":3,\"operation\":\""
        << operation << "\",\"known_digits\":"
        << value.known_digits << ",\"source_bidegree\":";
    write_bidegree(out,value.source_s,value.source_t);
    if(multiplier) {
        out << ",\"multiplier_bidegree\":";
        write_bidegree(out,lift.shift_s,lift.shift_t);
        out << ",\"multiplier\":";
        sparse(lift.shift_s, *multiplier);
    }
    out << ",\"target_bidegree\":";
    write_bidegree(out,value.target_s,value.target_t);
    out << ",\"input\":";
    sparse(value.source_s, value.input);
    out << ",\"output\":";
    sparse(value.target_s, value.output);
    out << ",\"verification\":{";
    if(multiplier) out << "\"multiplier_cycle\":true,";
    out << "\"augmentation\":true,\"signed_chain\":true,"
           "\"source_cycle\":true,\"primitive_reconstruction\":true,\"target_cycle\":true,"
           "\"known_digits\":" << value.known_digits << "},\"squares\":[";
    for(std::size_t i = 0; i < lift.squares.size(); ++i) {
        if(i) out << ',';
        out << "{\"k\":" << i << ",\"rows_checked\":" << lift.squares[i].rows_checked
            << ",\"nonzero_rows\":" << lift.squares[i].nonzero_rows << '}';
    }
    out << "]}\n";
    return out.str();
}

// Stream into a sibling temporary file. Publishing by hard link is atomic
// and never overwrites a previous or concurrently completed evaluation.
class EvaluationFile {
    std::string path_, temporary_;
    int file_;
public:
    explicit EvaluationFile(const std::string& path) : path_(path), temporary_(path + ".XXXXXX") {
        file_ = ::mkstemp(&temporary_[0]);
        if(file_ < 0) throw std::runtime_error("cannot create new evaluation output: " + path);
    }
    EvaluationFile(const EvaluationFile&) = delete;
    ~EvaluationFile() {
        if(file_ >= 0) ::close(file_);
        ::unlink(temporary_.c_str());
    }
    void append(const std::string& content) {
        std::size_t position = 0;
        while(position < content.size()) {
            const auto written = ::write(file_, content.data()+position, content.size()-position);
            if(written < 0 && errno == EINTR) continue;
            if(written <= 0) throw std::runtime_error("failed to write evaluation output: " + path_);
            position += static_cast<std::size_t>(written);
        }
    }
    void finish() {
        const int status = ::close(file_);
        file_ = -1;
        if(status != 0) throw std::runtime_error("failed to close evaluation output: " + path_);
        if(::link(temporary_.c_str(), path_.c_str()) != 0)
            throw std::runtime_error("cannot create new evaluation output: " + path_ + "; " + std::strerror(errno));
    }
};

struct Cochain {
    int s, t;
    p3::SparseVector terms;
};

struct ProductBlock {
    Cochain multiplier;
    std::vector<Cochain> inputs;
    int through_s = 0, source_degree = 0;
    explicit ProductBlock(Cochain value) : multiplier(std::move(value)) {}
};

void evaluate_batch(BP_Op& bp, const p3::SavedBPResolution& saved, int digits,
                    const std::string& input_path, const std::string& output_path) {
    std::ifstream input(input_path);
    if(!input) throw std::runtime_error("cannot read batch product request: " + input_path);
    std::vector<ProductBlock> blocks;
    int last_source = 0, max_degree = 0;
    std::string line;
    while(std::getline(input, line)) {
        std::istringstream fields(line);
        std::string action, s, t, term;
        if(!(fields >> action)) continue;
        if(!(fields >> s >> t))
            throw std::invalid_argument("batch request requires lift/apply S T [INDEX=SIGNED_INTEGER ...]");
        Cochain value{p3_integer(s.c_str(), "cochain filtration", 39),
                      p3_integer(t.c_str(), "cochain internal degree", 511), {}};
        while(fields >> term) value.terms.push_back(parse_term(term));
        if(action == "lift") {
            blocks.emplace_back(std::move(value));
        } else if(action == "apply" && !blocks.empty()) {
            auto& block = blocks.back();
            last_source = std::max(last_source, value.s + block.multiplier.s);
            max_degree = std::max(max_degree, value.t + block.multiplier.t);
            block.through_s = std::max(block.through_s, value.s);
            block.source_degree = std::max(block.source_degree, value.t);
            block.inputs.push_back(std::move(value));
        } else {
            throw std::invalid_argument("expected a lift followed by one or more apply records");
        }
    }
    if(input.bad()) throw std::runtime_error("failed to read batch product request: " + input_path);
    if(blocks.empty() || std::any_of(blocks.begin(), blocks.end(), [](const ProductBlock& b) {
            return b.inputs.empty(); }))
        throw std::invalid_argument("batch requires one or more evaluations for each multiplier");
    const p3::BPProductWorkspace workspace(bp, saved, last_source, max_degree);
    EvaluationFile output(output_path);
    std::size_t count = 0;
    for(const auto& block : blocks) {
        const auto& a = block.multiplier;
        const auto lift = workspace.lift(a.s, a.t, a.terms, block.through_s, block.source_degree, digits);
        const auto multiplier = p3::bp_extract_primitives(bp, saved.cofree.at(a.s), a.t, lift.cocycle, digits);
        for(const auto& b : block.inputs) {
            const auto value = workspace.evaluate(lift, b.s, b.t, b.terms);
            output.append(evaluation_json(value, lift, "yoneda_action", saved, bp.mon_index, &multiplier, &workspace));
            ++count;
        }
    }
    output.finish();
    std::cout << "PASS " << blocks.size() << " signed lifts, " << count
              << " ordered evaluations modulo 3^" << digits << '\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        if(argc < 5)
            throw std::invalid_argument(
                "usage: bp3_lift RAW_DIR INTERNAL_DEGREE LENGTH unit|alpha1 "
                "[--through-s S] [--max-source-degree T] [--known-digits N] [--trace] "
                "[--evaluate-s S --evaluate-t T (--term INDEX=SIGNED_INTEGER ... | --zero) --evaluate-output PATH]\n"
                "   or: bp3_lift RAW_DIR INTERNAL_DEGREE LENGTH batch --batch-input PATH --evaluate-output PATH [--known-digits N]");
        const int degree = p3_integer(argv[2], "internal degree", 511);
        const int length = p3_integer(argv[3], "resolution length", 39);
        const std::string name = argv[4];
        const bool batch = name == "batch";
        if(name != "unit" && name != "alpha1" && !batch)
            throw std::invalid_argument("expected unit, alpha1, or batch");
        const bool alpha1 = name == "alpha1";
        int through_s = 1, source_degree = degree - (alpha1 ? 4 : 0), digits = 40;
        bool trace = false, explicit_through = false, explicit_source_degree = false;
        bool evaluate = false, zero = false;
        int evaluate_s = -1, evaluate_t = -1;
        std::string evaluate_output, batch_input;
        p3::SparseVector input;
        for(int i = 5; i < argc; ++i) {
            const std::string option = argv[i];
            if(batch && option != "--known-digits" && option != "--batch-input" && option != "--evaluate-output")
                throw std::invalid_argument("unknown batch option: " + option);
            if(option == "--trace") {
                trace = true;
                continue;
            }
            if(option == "--zero") {
                zero = evaluate = true;
                continue;
            }
            if(i+1 == argc) throw std::invalid_argument("missing option value: " + option);
            if(option == "--through-s") {
                through_s = p3_integer(argv[++i], "source filtration", 39);
                explicit_through = true;
            } else if(option == "--max-source-degree") {
                source_degree = p3_integer(argv[++i], "source internal degree", 511);
                explicit_source_degree = true;
            }
            else if(option == "--known-digits") digits = p3_integer(argv[++i], "known digits", 40);
            else if(option == "--evaluate-s") {
                evaluate_s = p3_integer(argv[++i], "evaluation filtration",39);
                evaluate = true;
            } else if(option == "--evaluate-t") {
                evaluate_t = p3_integer(argv[++i], "evaluation internal degree",511);
                evaluate = true;
            } else if(option == "--term") {
                input.push_back(parse_term(argv[++i]));
                evaluate = true;
            } else if(batch && option == "--batch-input") {
                batch_input = argv[++i];
            } else if(option == "--evaluate-output") {
                evaluate_output = argv[++i];
                evaluate = !batch;
            }
            else throw std::invalid_argument("unknown option: " + option);
        }
        if(batch && (batch_input.empty() || evaluate_output.empty()))
            throw std::invalid_argument("batch requires --batch-input and --evaluate-output");
        p3::modulus_for_digits(digits);
        if(evaluate) {
            if(evaluate_s < 0 || evaluate_t < 0 || evaluate_output.empty())
                throw std::invalid_argument("evaluation requires --evaluate-s, --evaluate-t, and --evaluate-output");
            if(zero == !input.empty())
                throw std::invalid_argument("evaluation requires either --term entries or --zero");
            if(explicit_through && through_s < evaluate_s)
                throw std::invalid_argument("--through-s must include the evaluation source square");
            if(!explicit_through) through_s = evaluate_s;
            if(!explicit_source_degree) source_degree = evaluate_t;
            if(source_degree < evaluate_t)
                throw std::invalid_argument("--max-source-degree must include the evaluation bidegree");
        }

        const std::string prefix = std::string(argv[1]) + "/" + std::to_string(degree) + "_";
        Z3_Op z;
        matrix_mem<BP> etaL, r2l;
        matrix_mem<BPBP> delta;
        BP_Op bp(degree, &z, &etaL, &delta, &r2l);
        matrix<BP>::moduleOper = &bp.BPMod_opers;
        matrix<BPBP>::moduleOper = &bp.BPBPMod_opers;
        bp.initialize(prefix+"etaL", prefix+"R2L", prefix+"delta");
        const p3::SavedBPResolution saved(bp, prefix, length);
        if(batch) {
            evaluate_batch(bp, saved, digits, batch_input, evaluate_output);
            return 0;
        }
        const auto result = p3::build_bp_lift(bp, saved,
            alpha1 ? p3::BPSphereClass::alpha1 : p3::BPSphereClass::unit,
            through_s, source_degree, digits, trace ? &std::cout : nullptr);
        if(evaluate) {
            const auto product = p3::evaluate_bp_lift(bp,saved,result,evaluate_s,evaluate_t,input);
            EvaluationFile output(evaluate_output);
            output.append(evaluation_json(product,result,alpha1 ? "alpha1_action" : "unit_action",saved,bp.mon_index));
            output.finish();
        }
        for(std::size_t k = 0; k < result.squares.size(); ++k)
            std::cout << "square k=" << k << " checked=" << result.squares[k].rows_checked
                      << " nonzero=" << result.squares[k].nonzero_rows << '\n';
        std::cout << "PASS " << name << ": augmentation and dF = "
                  << (alpha1 ? "-Fd" : "Fd") << " modulo 3^" << digits
                  << "; shift (s,t)=(" << result.shift_s << "," << result.shift_t
                  << "); source t<=" << source_degree << ", squares k=0.." << through_s << '\n';
        return 0;
    } catch(const std::exception& error) {
        std::cerr << "bp3_lift: " << error.what() << '\n';
        return 1;
    }
}
