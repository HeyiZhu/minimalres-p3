"""Local diagonalization over Z/(3^N), with both changes of basis."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Diagonalization:
    """Column matrices with codomain_coordinates * A * domain_basis diagonal."""

    valuations: tuple
    domain_basis: tuple
    domain_coordinates: tuple
    codomain_basis: tuple
    codomain_coordinates: tuple


def valuation(value):
    """Return the 3-adic valuation of a nonzero integer."""
    if not value:
        raise ValueError("valuation of zero requires a precision bound")
    order = 0
    while value % 3 == 0:
        value //= 3
        order += 1
    return order


def apply(columns, vector, modulus, rows):
    """Apply a column matrix, including a map with empty domain or codomain."""
    if len(columns) != len(vector) or any(len(column) != rows for column in columns):
        raise ValueError("incompatible column matrix and vector dimensions")
    result = [0] * rows
    for column, coefficient in zip(columns, vector):
        if coefficient:
            for i, value in enumerate(column):
                result[i] += coefficient * value
    return tuple(value % modulus for value in result)


def _identity(size):
    return [[int(i == j) for i in range(size)] for j in range(size)]


def _balanced(value, modulus):
    return value if value <= modulus // 2 else value - modulus


def _pivot(reduced, start, rows, lower_bound):
    """Find the first minimum in column order, using the preceding Smith valuation."""
    best = None
    for j in range(start, len(reduced)):
        column = reduced[j]
        for i in range(start, rows):
            value = column[i]
            if not value:
                continue
            order = valuation(value)
            if order == lower_bound:
                return order, j, i
            if best is None or order < best[0]:
                best = order, j, i
    return best


def diagonalize(columns, rows, digits):
    """Isolate minimum-valuation pivots using unit-scaled cancellations.

    The input consists of columns of length ``rows``. The returned diagonal
    entries are 3**a for a in ``valuations``, followed by zeros. Each basis
    matrix is inverse to its coordinates matrix modulo 3**digits. Explicit
    row count distinguishes a zero-column map into a nonzero module.
    """
    if rows < 0 or digits < 1 or any(len(column) != rows for column in columns):
        raise ValueError("invalid column matrix shape or precision")
    modulus = 3 ** digits
    cols = len(columns)
    reduced = [[value % modulus for value in column] for column in columns]
    domain_basis = _identity(cols)
    domain_coordinates = _identity(cols)
    codomain_basis = _identity(rows)
    codomain_coordinates = _identity(rows)
    valuations = []

    for k in range(min(rows, cols)):
        # All remaining entries are still divisible by the preceding pivot.
        pivot = _pivot(reduced, k, rows, valuations[-1] if valuations else 0)
        if pivot is None:
            break
        order, pivot_col, pivot_row = pivot
        power = 3 ** order
        valuations.append(order)

        for matrix in (reduced, domain_basis):
            matrix[k], matrix[pivot_col] = matrix[pivot_col], matrix[k]
        for column in domain_coordinates:
            column[k], column[pivot_col] = column[pivot_col], column[k]

        for matrix in (reduced, codomain_coordinates):
            for column in matrix:
                column[k], column[pivot_row] = column[pivot_row], column[k]
        codomain_basis[k], codomain_basis[pivot_row] = codomain_basis[pivot_row], codomain_basis[k]

        # Lift the unit using the balanced coefficient to keep small integer
        # cancellations small. The row operation itself is invertible at N.
        unit = _balanced(reduced[k][k], modulus) // power
        inverse = pow(unit, -1, modulus)
        for matrix in (reduced, codomain_coordinates):
            for column in matrix:
                column[k] = column[k] * inverse % modulus
        codomain_basis[k] = [value * unit % modulus for value in codomain_basis[k]]

        # Clear below the pivot. Apply each inverse row operation to the
        # columns of the codomain basis, keeping witnesses in the input basis.
        for i in range(k + 1, rows):
            factor = _balanced(reduced[k][i], modulus) // power
            if factor:
                for matrix in (reduced, codomain_coordinates):
                    for column in matrix:
                        column[i] = (column[i] - factor * column[k]) % modulus
                codomain_basis[k] = [(a + factor * b) % modulus
                                     for a, b in zip(codomain_basis[k], codomain_basis[i])]

        # Clear to the right of the pivot and transport the domain basis.
        for j in range(k + 1, cols):
            factor = _balanced(reduced[j][k], modulus) // power
            if factor:
                for matrix in (reduced, domain_basis):
                    matrix[j] = [(a - factor * b) % modulus
                                 for a, b in zip(matrix[j], matrix[k])]
                for column in domain_coordinates:
                    column[k] = (column[k] + factor * column[j]) % modulus

    return Diagonalization(tuple(valuations), *(
        tuple(tuple(column) for column in matrix)
        for matrix in (domain_basis, domain_coordinates, codomain_basis, codomain_coordinates)
    ))
