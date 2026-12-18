#include "p3_local_linear.h"
#include "p3_verification.h"
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace p3 {
namespace local {
namespace {

Z3_Op& coefficient_ops() {
    // Fp_Op reports initialization. Reuse the operator across local checks.
    static thread_local Z3_Op ring;
    return ring;
}

void validate_shape(const Columns& columns, std::size_t rows) {
    for (const auto& column : columns)
        if (column.size() != rows)
            throw std::invalid_argument("column matrix has inconsistent dimensions");
}

Vector unit_vector(std::size_t size, std::size_t index) {
    Vector result(size, 0);
    result[index] = 1;
    return result;
}

Columns identity(std::size_t size) {
    Columns result;
    result.reserve(size);
    for (std::size_t i = 0; i < size; ++i)
        result.push_back(unit_vector(size, i));
    return result;
}

void swap_rows(Columns& matrix, std::size_t i, std::size_t j) {
    for (auto& column : matrix)
        std::swap(column[i], column[j]);
}

Z3 add_scaled(Z3 value, Z3 scale, Z3 term, Z3 modulus, Z3_Op& ring) {
    return ring.add(value, ring.multiply(scale, term)) % modulus;
}

struct Pivot {
    std::size_t column;
    std::size_t row;
    int valuation;
};

Pivot choose_pivot(const Columns& matrix, std::size_t rows, std::size_t start,
                   int digits, Z3_Op& ring) {
    Pivot best{start, start, digits};
    for (std::size_t j = start; j < matrix.size(); ++j) {
        for (std::size_t i = start; i < rows; ++i) {
            if (matrix[j][i] == 0) continue;
            const int valuation = static_cast<int>(ring.valuation(matrix[j][i]));
            // The first minimum is the lexicographic (column, row) tie-break.
            if (valuation < best.valuation)
                best = {j, i, valuation};
        }
    }
    return best;
}

void verify(const Columns& original, std::size_t rows, const Diagonalization& result,
            Z3 modulus, Z3_Op& ring) {
    const std::size_t cols = original.size();
    for (std::size_t j = 0; j < cols; ++j) {
        const auto& basis = result.domain_basis[j];
        if (apply(result.domain_coordinates, basis, modulus, cols) != unit_vector(cols, j))
            throw std::logic_error("domain coordinate change is not invertible");
        Vector expected(rows, 0);
        if (j < result.valuations.size())
            expected[j] = ring.power_p(result.valuations[j]);
        const auto image = apply(original, basis, modulus, rows);
        if (apply(result.codomain_coordinates, image, modulus, rows) != expected)
            throw std::logic_error("diagonalization fails on an original matrix column");
    }
    for (std::size_t i = 0; i < rows; ++i)
        if (apply(result.codomain_coordinates, result.codomain_basis[i], modulus, rows)
            != unit_vector(rows, i))
            throw std::logic_error("codomain coordinate change is not invertible");
}

} // namespace

Vector apply(const Columns& columns, const Vector& vector, Z3 modulus, std::size_t rows) {
    if (modulus == 0 || Z3_modulus % modulus != 0)
        throw std::invalid_argument("local modulus must divide 3^40");
    if (columns.size() != vector.size())
        throw std::invalid_argument("incompatible column matrix and vector dimensions");
    validate_shape(columns, rows);
    auto& ring = coefficient_ops();
    Vector result(rows, 0);
    for (std::size_t j = 0; j < columns.size(); ++j) {
        const Z3 coefficient = vector[j] % modulus;
        if (coefficient == 0) continue;
        for (std::size_t i = 0; i < rows; ++i)
            result[i] = add_scaled(result[i], coefficient, columns[j][i], modulus, ring);
    }
    return result;
}

Diagonalization diagonalize(const Columns& columns, std::size_t rows, int digits) {
    const Z3 modulus = modulus_for_digits(digits);
    validate_shape(columns, rows);
    auto& ring = coefficient_ops();
    const std::size_t cols = columns.size();
    Columns reduced = columns;
    for (auto& column : reduced)
        for (auto& value : column)
            value %= modulus;

    Diagonalization result{{}, identity(cols), identity(cols), identity(rows), identity(rows)};
    auto& domain_basis = result.domain_basis;
    auto& domain_coordinates = result.domain_coordinates;
    auto& codomain_basis = result.codomain_basis;
    auto& codomain_coordinates = result.codomain_coordinates;
    for (std::size_t k = 0; k < std::min(rows, cols); ++k) {
        const Pivot pivot = choose_pivot(reduced, rows, k, digits, ring);
        if (pivot.valuation == digits) break;
        result.valuations.push_back(pivot.valuation);

        std::swap(reduced[k], reduced[pivot.column]);
        std::swap(domain_basis[k], domain_basis[pivot.column]);
        swap_rows(domain_coordinates, k, pivot.column);

        swap_rows(reduced, k, pivot.row);
        swap_rows(codomain_coordinates, k, pivot.row);
        std::swap(codomain_basis[k], codomain_basis[pivot.row]);

        // A balanced quotient supplies a section for the elementary operation.
        // Its missing digits do not affect cancellation against this pivot.
        const Z3 unit = ring.divide_with_precision(reduced[k][k], pivot.valuation, digits).value;
        const Z3 inverse = ring.inverse(unit);
        for (auto* matrix : {&reduced, &codomain_coordinates})
            for (auto& column : *matrix)
                column[k] = ring.multiply(column[k], inverse) % modulus;
        for (auto& value : codomain_basis[k])
            value = ring.multiply(value, unit) % modulus;

        for (std::size_t i = k + 1; i < rows; ++i) {
            const Z3 factor = ring.divide_with_precision(reduced[k][i], pivot.valuation, digits).value;
            if (factor == 0) continue;
            const Z3 negative = ring.minus(factor);
            for (auto* matrix : {&reduced, &codomain_coordinates})
                for (auto& column : *matrix)
                    column[i] = add_scaled(column[i], negative, column[k], modulus, ring);
            // Carry the inverse row operation into the codomain basis.
            for (std::size_t j = 0; j < rows; ++j)
                codomain_basis[k][j] = add_scaled(codomain_basis[k][j], factor,
                                                  codomain_basis[i][j], modulus, ring);
        }

        for (std::size_t j = k + 1; j < cols; ++j) {
            const Z3 factor = ring.divide_with_precision(reduced[j][k], pivot.valuation, digits).value;
            if (factor == 0) continue;
            const Z3 negative = ring.minus(factor);
            for (std::size_t i = 0; i < rows; ++i)
                reduced[j][i] = add_scaled(reduced[j][i], negative, reduced[k][i], modulus, ring);
            for (std::size_t i = 0; i < cols; ++i)
                domain_basis[j][i] = add_scaled(domain_basis[j][i], negative, domain_basis[k][i],
                                                 modulus, ring);
            // Carry the inverse column operation into the domain coordinates.
            for (auto& column : domain_coordinates)
                column[k] = add_scaled(column[k], factor, column[j], modulus, ring);
        }
    }
    verify(columns, rows, result, modulus, ring);
    return result;
}

} // namespace local
} // namespace p3
