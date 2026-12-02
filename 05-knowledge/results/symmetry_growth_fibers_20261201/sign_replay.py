"""Independent finite checks of the coordinate-sign and clock correspondence."""
from itertools import combinations, permutations, product

from arithmetic_replay import fixed_multipliers, pisano
from tournament_replay import automorphisms


def signs(d):
    return tuple(product((1, -1), repeat=d))


def apply_sign(word, sign, modulus):
    return tuple(a * b % modulus for a, b in zip(word, sign))


def subspaces(d, p):
    """Each reduced row echelon basis once, including dimension zero."""
    for rank in range(d + 1):
        for pivots in combinations(range(d), rank):
            free = [(i, j) for i, pivot in enumerate(pivots)
                    for j in range(pivot + 1, d) if j not in pivots]
            for values in product(range(p), repeat=len(free)):
                rows = [[0] * d for _ in pivots]
                for i, pivot in enumerate(pivots):
                    rows[i][pivot] = 1
                for (i, j), val in zip(free, values):
                    rows[i][j] = val
                space = {tuple(sum(t * row[j] for t, row in zip(coeffs, rows)) % p
                               for j in range(d)) for coeffs in product(range(p), repeat=rank)}
                yield rows, space


def class_groups(d, p):
    total = 0
    realized = set()
    for basis, space in subspaces(d, p):
        allowed = frozenset(sig for sig in signs(d)
                            if all(apply_sign(w, sig, p) in space for w in basis))
        equalities = [(i, j) for i, j in combinations(range(d), 2)
                      if all(sig[i] == sig[j] for sig in allowed)]
        recovered = frozenset(sig for sig in signs(d) if all(sig[i] == sig[j] for i, j in equalities))
        assert recovered == allowed
        realized.add(allowed)
        total += 1
    return total, len(realized)


def four_groups(d):
    ones = (1,) * d
    total = 0
    for _, code in subspaces(d, 2):
        if ones not in code:
            continue
        residue = {tuple(2 * x + shift for x in w) for w in code for shift in (0, 1)}
        for sig in signs(d):
            expected = tuple(int(t < 0) for t in sig) in code
            assert all(apply_sign(w, sig, 4) in residue for w in residue) == expected
        total += 1
    return total


def graph_tournament(d, chosen):
    """All earlier blocks point forward except the three arcs of each marked matching."""
    gap = 2 * d
    starts = [i * (3 + gap) for i in range(d)]
    n = starts[-1] + 3
    rows = [sum(1 << j for j in range(i + 1, n)) for i in range(n)]

    def reverse(i, j):
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i

    for start in starts:
        reverse(start, start + 2)
    for i, j in chosen:
        for k in range(3):
            reverse(starts[i] + k, starts[j] + k)
    return starts, rows


def graph_checks():
    d = 3
    base = [pisano(p) for p in (11, 29, 199)]
    pair_primes = {(0, 1): 71, (0, 2): 331, (1, 2): 229769}
    for k in range(4):
        for chosen in combinations(pair_primes, k):
            expected = {s for s in signs(d) if all(s[i] == s[j] for i, j in chosen)}
            periods = base + [pisano(pair_primes[e]) for e in chosen]
            time_signs = {tuple(1 if u % m == 1 else -1 for m in base)
                          for u in fixed_multipliers(periods)}
            words = {w for w in product(range(3), repeat=d) if all(w[i] == w[j] for i, j in chosen)}
            code_signs = {s for s in signs(d) if all(apply_sign(w, s, 3) in words for w in words)}
            assert expected == time_signs == code_signs
            starts, rows = graph_tournament(d, chosen)
            group = automorphisms(rows)
            rotations = {tuple(g[i] - i for i in starts) for g in group}
            predicted = {v for v in product(range(3), repeat=d) if all(v[i] == v[j] for i, j in chosen)}
            assert rotations == predicted and len(group) == len(predicted)
    print("Each of 8 graphs on 3 labelled vertices has identical clock and lattice signs and predicted triangle rotations.")


def lattice_flag_check(order):
    """Enumerate actual ternary residues at each squared cutoff."""
    d = 3
    lengths = [12 + 4 * stage for stage in (1, 2, 3)]
    n = d + sum(lengths)
    base = (lengths[-1] + 3) * n + 1
    cols = [[0] * d for _ in order]
    pos = d
    for e, (i, j) in enumerate(order):
        cols[e][i] = 1
        cols[e][j] = -1
    weights = [base + i + 1 for i in range(n)]
    tag_weights = []
    for length in lengths:
        tag_weights.append(sum(weights[pos:pos + length]))
        pos += length
    words = {}
    for coeff in product(range(3), repeat=len(order)):
        old = tuple(sum(c * row[i] for c, row in zip(coeff, cols)) % 3 for i in range(d))
        cost = sum(w for x, w in zip(old, weights) if x)
        cost += sum(w for c, w in zip(coeff, tag_weights) if c)
        words[old + coeff] = cost
    cutoffs = [9 * (base + n)] + [(length + 2) * (base + n) for length in lengths]
    for t, cutoff in enumerate(cutoffs):
        short = {word for word, w in words.items() if w <= cutoff}
        # All entries in one active tag must rotate together for its own
        # generator to stay in the code. Inactive tags never occur in short words.
        projected = {s[:d] for s in signs(d + len(order))
                     if all(apply_sign(w, s, 3) in short for w in short)}
        expected = {s for s in signs(d) if all(s[i] == s[j] for i, j in order[:t])}
        assert projected == expected


def main():
    assert class_groups(4, 3) == (212, 15)
    print("All 212 ternary subspaces in dimension 4 realize exactly the 15 partition sign groups.")
    count = four_groups(5)
    assert count == 67
    print(f"All {count} eligible binary sign groups in dimension 5 realized modulo 4.")
    graph_checks()
    for order in permutations(combinations(range(3), 2)):
        lattice_flag_check(order)
    print("All 24 observation stages in six orders of the three edges verified by minimum residue norms.")


if __name__ == '__main__':
    main()
