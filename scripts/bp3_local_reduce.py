"""Cycle coordinates and witnessed relations in one bounded BP bidegree."""

from itertools import chain

from bp3_local_linear import apply, diagonalize, valuation


def _unit(size, index):
    return tuple(int(i == index) for i in range(size))


def _balanced(value, modulus):
    value %= modulus
    return value if value <= modulus // 2 else value - modulus


def _encode(vector, modulus):
    return [str(_balanced(value, modulus)) for value in vector]


def _checked_diagonalize(columns, rows, digits):
    result = diagonalize(columns, rows, digits)
    modulus = 3 ** digits
    for i, basis in enumerate(result.domain_basis):
        if apply(result.domain_coordinates, basis, modulus, len(columns)) != _unit(len(columns), i):
            raise ArithmeticError("domain coordinate change is not invertible")
        image = apply(columns, basis, modulus, rows)
        actual = apply(result.codomain_coordinates, image, modulus, rows)
        expected = tuple(3 ** result.valuations[i] if j == i and i < len(result.valuations)
                         else 0 for j in range(rows))
        if actual != expected:
            raise ArithmeticError("diagonalization fails on an original matrix column")
    for i, basis in enumerate(result.codomain_basis):
        if apply(result.codomain_coordinates, basis, modulus, rows) != _unit(rows, i):
            raise ArithmeticError("codomain coordinate change is not invertible")
    return result


def _preferred_basis(candidates, size):
    """Extend the independent candidates modulo 3 to a basis."""
    if not candidates:
        return tuple(_unit(size, i) for i in range(size)), 0
    pivots = {}
    basis = []
    seed_count = 0
    for i, vector in enumerate(chain(candidates, (_unit(size, i) for i in range(size)))):
        row = [value % 3 for value in vector]
        if not any(row):
            continue
        for pivot, reduced in pivots.items():
            scale = row[pivot]
            if scale:
                row = [(x - scale * y) % 3 for x, y in zip(row, reduced)]
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is None:
            continue
        pivots[pivot] = [value * row[pivot] % 3 for value in row]
        basis.append(vector)
        seed_count += int(i < len(candidates))
        if len(basis) == size:
            break
    return tuple(basis), seed_count


class LocalReducer:
    """Reduce N-digit cycles in one bidegree using the two adjacent maps.

    Matrices are column-oriented. None denotes a missing differential.
    The presentation is the reduction of N-digit cycles modulo 3^M,
    divided by the reduced incoming boundaries. Here M = N minus the
    largest visible outgoing pivot valuation.
    """

    def __init__(self, incoming, outgoing, size, outgoing_rows, digits,
                 cutoff=None, cycle_candidates=(), boundary_candidates=()):
        if not 1 <= digits <= 40 or min(size, outgoing_rows) < 0:
            raise ValueError("invalid local precision or dimensions")
        self.size = size
        self.outgoing_rows = outgoing_rows
        self.input_digits = self.known_digits = digits
        self.cutoff = cutoff
        self.modulus = self.input_modulus = 3 ** digits
        self.incoming = None if incoming is None else tuple(self._vector(v, size) for v in incoming)
        self.incoming_size = len(self.incoming or ())
        self.outgoing = None if outgoing is None else tuple(self._vector(v, outgoing_rows) for v in outgoing)
        if self.outgoing is not None and len(self.outgoing) != size:
            raise ValueError("outgoing map has the wrong source dimension")

        self._presentation = {
            "status": "presented_mod_precision",
            "input_digits": digits, "known_digits": digits, "cutoff": cutoff,
            "outgoing_pivot_valuations": [], "generators": [],
            "relations": [], "cyclic_factors": [],
            "seed_counts": {"cycle_basis": 0, "boundary_source_basis": 0},
        }
        self._pending_relations = None
        if self.outgoing is None:
            self._presentation["status"] = "unresolved_missing_outgoing"
            return
        if self.incoming is None:
            self._presentation["status"] = "unresolved_missing_incoming"
            return
        if any(any(self._out(v)) for v in self.incoming):
            raise ValueError("adjacent maps fail d^2 = 0 at the requested precision")

        outgoing_form = _checked_diagonalize(self.outgoing, outgoing_rows, digits)
        self.pivot_count = len(outgoing_form.valuations)
        self.out_coordinates = outgoing_form.domain_coordinates
        kernel = outgoing_form.domain_basis[self.pivot_count:]
        self.known_digits = digits - max(outgoing_form.valuations, default=0)
        self.modulus = 3 ** self.known_digits

        # Recheck the table witnesses at N. Dividing a boundary gives fewer
        # known digits. A chosen lift can seed a cycle only after d(lift)=0
        # is verified independently at N.
        seeds = [self._vector(v, size) for v in cycle_candidates]
        preimage_seeds = []
        for tag, boundary in boundary_candidates:
            tag = self._vector(tag, self.incoming_size)
            boundary = self._vector(boundary, size)
            if not any(boundary) or self._in(tag, self.input_modulus) != boundary:
                continue
            preimage_seeds.append(tag)
            power = 3 ** min(valuation(value) for value in boundary if value)
            seeds.append(tuple(_balanced(value, self.input_modulus) // power for value in boundary))

        seed_coordinates = []
        for seed in seeds:
            if not any(value % 3 for value in seed):
                continue
            if any(self._out(seed)):
                continue
            coordinates = apply(self.out_coordinates, seed, self.input_modulus, size)
            if not any(coordinates[:self.pivot_count]):
                seed_coordinates.append(coordinates[self.pivot_count:])
        self.cycles = kernel
        self.kernel_coordinates = None
        cycle_count = 0
        if seed_coordinates:
            kernel_basis, cycle_count = _preferred_basis(seed_coordinates, len(kernel))
            self.cycles = tuple(apply(kernel, v, self.input_modulus, size) for v in kernel_basis)
            basis_form = _checked_diagonalize(kernel_basis, len(kernel), digits)
            if basis_form.valuations != (0,) * len(kernel):
                raise ArithmeticError("preferred cycle coordinates do not form a basis")
            # If R B V = I, the inverse of the preferred basis B is V R.
            self.kernel_coordinates = tuple(
                apply(basis_form.domain_basis, v, self.input_modulus, len(kernel))
                for v in basis_form.codomain_coordinates
            )

        self.preimage_basis, boundary_count = _preferred_basis(preimage_seeds, self.incoming_size)
        boundaries = (tuple(self._in(v, self.modulus) for v in self.preimage_basis)
                      if boundary_count else self.incoming)
        relations = tuple(self._coordinates(v) for v in boundaries)
        self.incoming_form = _checked_diagonalize(relations, len(kernel), self.known_digits)
        self._pending_relations = relations, boundaries
        self._presentation.update(
            known_digits=self.known_digits,
            outgoing_pivot_valuations=list(outgoing_form.valuations),
            seed_counts={"cycle_basis": cycle_count, "boundary_source_basis": boundary_count},
        )

    def _vector(self, vector, size):
        if len(vector) != size or any(type(value) is not int for value in vector):
            raise ValueError("invalid local coefficient vector")
        return tuple(value % self.input_modulus for value in vector)

    def _out(self, vector):
        return apply(self.outgoing, vector, self.input_modulus, self.outgoing_rows)

    def _in(self, preimage, modulus):
        return apply(self.incoming, preimage, modulus, self.size)

    def _cycle_check(self, vector):
        check = {"known_digits": self.input_digits, "cutoff": self.cutoff,
                 "residual_min_valuation": None, "residual": None}
        if self.outgoing is None:
            return dict(check, status="unknown_missing_differential")
        residual = self._out(vector)
        check["residual"] = _encode(residual, self.input_modulus)
        if not any(residual):
            return dict(check, status="cycle_mod_precision")
        order = min(valuation(value) for value in residual if value)
        status = "truncated_noncycle" if self.cutoff is not None and order > self.cutoff else "noncycle"
        return dict(check, status=status, residual_min_valuation=order)

    def _coordinates(self, vector):
        coordinates = apply(self.out_coordinates, vector, self.modulus, self.size)
        if any(coordinates[:self.pivot_count]):
            raise ArithmeticError("outgoing pivot component survives at quotient precision")
        if self.kernel_coordinates is None:
            return coordinates[self.pivot_count:]
        return apply(self.kernel_coordinates, coordinates[self.pivot_count:],
                     self.modulus, len(self.cycles))

    def _checked_cycle(self, identifier, vector):
        check = self._cycle_check(vector)
        if check["status"] != "cycle_mod_precision":
            raise ArithmeticError("kernel basis vector fails its cycle check")
        return {"id": identifier, "cochain": _encode(vector, self.input_modulus),
                "cycle_check": check}

    def _relation(self, coordinates, preimage, boundary):
        cycle_sum = apply(self.cycles, coordinates, self.modulus, self.size)
        residual = tuple((a - b) % self.modulus for a, b in zip(cycle_sum, boundary))
        if any(residual):
            raise ArithmeticError("relation witness fails in the primitive basis")
        return {"coefficients": _encode(coordinates, self.modulus),
                "preimage": _encode(preimage, self.modulus),
                "residual": _encode(residual, self.modulus),
                "known_digits": self.known_digits}

    def _factor(self, index, coordinates):
        cochain = apply(self.cycles, tuple(_balanced(v, self.modulus) for v in coordinates),
                        self.input_modulus, self.size)
        form = self.incoming_form
        exponent = form.valuations[index] if index < len(form.valuations) else None
        witness = None
        if exponent is not None:
            witness = apply(self.preimage_basis, form.domain_basis[index],
                            self.modulus, self.incoming_size)
            self._relation(tuple(3 ** exponent * v for v in coordinates), witness,
                           self._in(witness, self.modulus))
        status = "no_visible_relation"
        if exponent is not None:
            status = "killed_by_boundary" if exponent == 0 else "order_mod_precision"
        return dict(self._checked_cycle(f"g{index}", cochain),
                    coordinates=_encode(coordinates, self.modulus), status=status,
                    annihilator_exponent=exponent, known_digits=self.known_digits,
                    preimage=None if witness is None else _encode(witness, self.modulus))

    @property
    def status(self):
        return self._presentation["status"]

    def torsion_factors(self):
        """Return the nonunit Smith factors with their verified cochain witnesses."""
        form = self.incoming_form
        return [(i, self._factor(i, form.codomain_basis[i]))
                for i, exponent in enumerate(form.valuations) if exponent]

    def presentation(self):
        # Full presentations include unit relations and every intermediate cycle.
        # Chart callers need these records only for surviving summands.
        if self._pending_relations is not None:
            relations, boundaries = self._pending_relations
            self._presentation.update(
                generators=[self._checked_cycle(f"z{i}", v) for i, v in enumerate(self.cycles)],
                relations=[self._relation(v, tag, boundary)
                           for v, tag, boundary in zip(relations, self.preimage_basis, boundaries)
                           if any(v)],
                cyclic_factors=[self._factor(i, v)
                               for i, v in enumerate(self.incoming_form.codomain_basis)],
            )
            self._pending_relations = None
        return self._presentation

    def reduce(self, w):
        w = self._vector(w, self.size)
        check = self._cycle_check(w)
        status = self._presentation["status"]
        if check["status"] in ("noncycle", "truncated_noncycle"):
            status = "unresolved_" + check["status"]
        result = {
            "status": status, "input_digits": self.input_digits,
            "known_digits": self.input_digits, "cycle_check": check,
            "input": _encode(w, self.input_modulus), "coordinates": None,
            "normal_coordinates": None, "preimage": None,
            "residual": None, "identity_verified": False,
        }
        if status != "presented_mod_precision":
            return result

        form = self.incoming_form
        normal = list(apply(form.codomain_coordinates, self._coordinates(w),
                            self.modulus, len(self.cycles)))
        multiples = [0] * self.incoming_size
        for i, order in enumerate(form.valuations):
            coefficient = _balanced(normal[i], self.modulus)
            multiples[i], normal[i] = divmod(coefficient, 3 ** order)
        coordinates = apply(form.codomain_basis, normal, self.modulus, len(self.cycles))
        source = apply(form.domain_basis, multiples, self.modulus, self.incoming_size)
        preimage = apply(self.preimage_basis, source, self.modulus, self.incoming_size)

        cycle_sum = apply(self.cycles, coordinates, self.modulus, self.size)
        boundary = self._in(preimage, self.modulus)
        residual = tuple((a - b - c) % self.modulus for a, b, c in zip(w, cycle_sum, boundary))
        if any(residual):
            raise ArithmeticError("reduction identity fails in the primitive basis")
        return dict(result, status="reduced_mod_precision" if any(normal) else "zero_mod_precision",
                    known_digits=self.known_digits,
                    coordinates=_encode(coordinates, self.modulus),
                    normal_coordinates=[str(v) for v in normal],
                    preimage=_encode(preimage, self.modulus),
                    residual=_encode(residual, self.modulus), identity_verified=True)
