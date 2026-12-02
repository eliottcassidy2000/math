"""Exact tournament split census and rational contraction certificates. Requires SymPy."""

from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from sympy import Matrix, Rational


CORPUS = Path(__file__).resolve().parents[3] / "session212/cycle-spectrum/tournaments8.txt"
DIGEST = "86df994d7c4f535d1ea7fc7f452c07177a426f5fe12efa37e2134dbe0f192f5b"
SURVIVORS = (3279, 3299, 3300, 4939, 4940, 5936, 6557)
DUALS = {
    (3279, 6557): (3, 4, 5, 7, 6, 1, 2, 0),
    (3299, 4939): (4, 5, 7, 6, 0, 2, 1, 3),
    (3300, 4940): (4, 5, 6, 7, 0, 1, 2, 3),
    (5936, 5936): (5, 4, 7, 6, 1, 0, 3, 2),
}
CERTIFICATES = {
    3279: (
        (0, 1, 2, 3, 4, 5, 7, 9, 10),
        (7727270185, 6347384933, -6873840830, -7262941019, 6842369177,
         6207635242, 800302966, 7442700847, -4072717217, -9618031593,
         -1154151034, -3820754879),
    ),
    3300: (
        (0, 1, 3, 4, 7, 8, 9, 10, 11, 12, 13, 14, 15),
        (-1698569102, 3004111674, 3873012879, -99354217, 15698981576,
         9644970128, 2188094012, 9757676188, 8253338491, 2024552967,
         13790280788, -1383019755, 6092786476, 6866298555, 5699364249,
         9732453382),
    ),
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def arcs(tournament):
    return [(i, j) for i, mask in enumerate(tournament)
            for j in range(len(tournament)) if mask >> j & 1]


def rhombi(rows):
    """None means some pair on one shore has three or more common neighbors."""
    n = len(rows)
    columns = [sum((row >> j & 1) << i for i, row in enumerate(rows)) for j in range(n)]
    faces = []
    for i, j in combinations(range(n), 2):
        targets = rows[i] & rows[j]
        if max(targets.bit_count(), (columns[i] & columns[j]).bit_count()) > 2:
            return None
        if targets.bit_count() == 2:
            k, ell = (v for v in range(n) if targets >> v & 1)
            faces.append((i, j, n + k, n + ell))
    return faces


def midpoint_coordinates(n, faces):
    """A rational vector for each site, relative to an arbitrary vector basis."""
    constraints = [[1] + [0] * (2 * n - 1)]
    for i, j, k, ell in faces:
        row = [0] * (2 * n)
        row[i] = row[j] = 1
        row[k] = row[ell] = -1
        constraints.append(row)
    basis = Matrix(constraints).nullspace()
    if not basis:
        return None
    positions = Matrix.hstack(*basis)
    if len({tuple(row) for row in positions.tolist()}) == 2 * n:
        return positions
    return None


def extensions(rows):
    n = len(rows)
    for mask in range(1 << n):
        yield tuple(row | ((1 - (mask >> i & 1)) << n)
                    for i, row in enumerate(rows)) + (mask,)


def forced_unit_pairs(rows, positions):
    n = len(rows)
    coefficients = list(combinations_with_replacement(range(positions.cols), 2))
    edges = {(i, n + j) for i, j in arcs(rows)}

    def lifted(i, j):
        diff = positions.row(i) - positions.row(j)
        return [diff[a] * diff[b] * (1 + (a != b)) for a, b in coefficients] + [1]

    kernel = Matrix([lifted(i, j) for i, j in sorted(edges)]).nullspace()
    forced = []
    for i, j in combinations(range(2 * n), 2):
        if (i, j) not in edges:
            row = Matrix([lifted(i, j)])
            if all((row * v)[0] == 0 for v in kernel):
                forced.append((i, j))
    return forced


def augmented(rows, pairs):
    result = list(rows)
    for i, j in pairs:
        result[i] |= 1 << (j - len(rows))
    return result


def certify_exact(rows, positions, pivots, numerators):
    n = len(rows)
    edges = {(i, n + j) for i, j in arcs(rows)}
    center = [Rational(x, 10**10) for x in numerators]
    radius = Rational(1, 10**6)
    directions = set()
    for i, j in edges:
        v = positions.row(i) - positions.row(j)
        first = next(a for a in v if a)
        directions.add(tuple(v if first < 0 else -v))

    def at_center(v):
        return tuple(sum(a * center[2 * i + dim] for i, a in enumerate(v))
                     for dim in (0, 1))

    jacobian = []
    residual = []
    hessian_bound = 0
    for v in sorted(directions):
        xy = at_center(v)
        residual.append(xy[0] ** 2 + xy[1] ** 2 - 1)
        jacobian.append([2 * v[j // 2] * xy[j % 2] for j in pivots])
        hessian_bound = max(hessian_bound, 4 * sum(abs(a) for a in v) ** 2)
    check(len(center) == 2 * positions.cols and len(directions) == len(pivots),
          "Incorrect certificate dimensions")
    inverse = Matrix(jacobian).inv()
    inverse_norm = max(sum(abs(a) for a in inverse.row(j)) for j in range(inverse.rows))
    max_residual = max(abs(a) for a in residual)
    check(inverse_norm < 7 and hessian_bound <= 100 and max_residual < Rational(1, 10**9),
          "Contraction constants")
    lip = inverse_norm * hessian_bound * radius
    check(lip < 1 and inverse_norm * max_residual + lip * radius < radius,
          "Newton map must preserve its closed cube and strictly contract")
    for i, j in combinations(range(2 * n), 2):
        v = positions.row(i) - positions.row(j)
        x, y = at_center(v)
        error = radius * sum(abs(a) for a in v)
        delta = 2 * error * (abs(x) + abs(y)) + 2 * error**2
        norm = x**2 + y**2
        check(norm - delta > Rational(1, 200), "Two sites may coincide")
        if (i, j) not in edges:
            check(abs(norm - 1) - delta > Rational(1, 40), "Unintended unit distance")


def main():
    raw = CORPUS.read_bytes()
    check(sha256(raw).hexdigest() == DIGEST, "Unexpected order-eight input")
    tournaments = [tuple(map(int, line.split())) for line in raw.splitlines()]
    check(len(tournaments) == 6880, "Order-eight input size")
    survivors = {}
    codegree_count = 0
    for index, rows in enumerate(tournaments):
        faces = rhombi(rows)
        if faces is not None:
            codegree_count += 1
            coords = midpoint_coordinates(8, faces)
            if coords is not None:
                survivors[index] = coords
    check(codegree_count == 30 and tuple(survivors) == SURVIVORS, "Order-eight census")
    extension_count = 0
    valid_count = 0
    for index in survivors:
        for rows in extensions(tournaments[index]):
            faces = rhombi(rows)
            if faces is not None:
                extension_count += 1
                valid_count += midpoint_coordinates(9, faces) is not None
    check((extension_count, valid_count) == (8, 0), "Order-nine census")
    print("n=8: 6880 classes, 30 pass codegrees, 7 pass midpoints")
    print("n=9: 1792 extension presentations, 8 pass codegrees, 0 pass midpoints")

    forced = {index: forced_unit_pairs(tournaments[index], coords)
              for index, coords in survivors.items()}
    check(forced == {
        3279: [], 3299: [(1, 13), (2, 14), (3, 12)], 3300: [],
        4939: [(0, 14), (1, 15), (2, 13)], 4940: [],
        5936: [(0, 13), (3, 8), (5, 14)], 6557: [],
    }, "Forced nontarget pairs")
    check(rhombi(augmented(tournaments[5936], forced[5936])) is None,
          "Forced edges should create three common neighbors")
    for (first, second), permutation in DUALS.items():
        check(set(permutation) == set(range(8)), "Duality map must be bijective")
        reversed_edges = {(permutation[j], permutation[i]) for i, j in arcs(tournaments[first])}
        check(reversed_edges == set(arcs(tournaments[second])), "Incorrect duality map")
    addresses = (0, 10, 12, 9, 6, 5, 3, 15, 7, 1, 2, 4, 11, 14, 13, 8)
    check(set(addresses) == set(range(16)), "Cube labels must be bijective")
    check(all((addresses[i] ^ addresses[8 + j]).bit_count() == 1
              for i, j in arcs(tournaments[3299])), "A prescribed cube edge is absent")
    for index, (pivots, center) in CERTIFICATES.items():
        certify_exact(tournaments[index], survivors[index], pivots, center)
    print("n=8: exact 3279, 3300, 4940, 6557; weak only 3299, 4939")
    print("Both rational contraction certificates and four dualities verified.")


if __name__ == "__main__":
    main()
