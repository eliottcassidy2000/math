"""Exact controls for the five-site negative switch and its same-root iterates."""

from itertools import combinations, product


def tournament(n, mask):
    rows = [0]*n
    for bit, (i, j) in enumerate(combinations(range(n), 2)):
        if (mask >> bit) & 1:
            i, j = j, i
        rows[i] |= 1 << j
    return tuple(rows)


def path_counts(rows):
    """H on every subset, and counts by last vertex."""
    n = len(rows)
    size = 1 << n
    ends = [[0]*n for _ in range(size)]
    total = [1] + [0]*(size-1)
    incoming = [sum(1 << i for i, row in enumerate(rows) if row >> j & 1)
                for j in range(n)]
    for mask in range(1, size):
        if mask.bit_count() == 1:
            ends[mask][mask.bit_length()-1] = 1
        else:
            for j in range(n):
                if mask >> j & 1:
                    prev = ends[mask ^ (1 << j)]
                    choices = incoming[j] & mask
                    while choices:
                        bit = choices & -choices
                        ends[mask][j] += prev[bit.bit_length()-1]
                        choices ^= bit
        total[mask] = sum(ends[mask])
    return total, ends


def profiles(rows):
    n = len(rows)
    full = (1 << n)-1
    h, ends = path_counts(rows)
    _, starts = path_counts(tuple((full ^ row) ^ (1 << i) for i, row in enumerate(rows)))
    q = sum(h[m]*h[full ^ m] for m in range(full+1))
    return [(h[full], sum(starts[m][i]*h[full ^ m] for m in range(full+1)),
             ends[full][i], q, sum(ends[m][i]*h[full ^ m] for m in range(full+1)),
             starts[full][i], h[full ^ (1 << i)]) for i in range(n)]


def right_state(rows, b):
    h, _, _, _, r, s, d = profiles(rows)[b]
    return h, r, s, d


def prepend(A, B, b):
    n = len(A)
    a = n-1
    tail = ((1 << len(B))-1) << n
    rows = [row | tail for row in A] + [row << n for row in B]
    rows[a] ^= 1 << (n+b)
    rows[n+b] ^= 1 << a
    return tuple(rows), n+b


def update(state, bit):
    h, r, s, d = state
    return 9*h+9*r-(1+2*bit)*s, 84*r-(15+6*bit)*d, d, 9*d


def core_minimum():
    total = 0
    for n in range(1, 5):
        e = n*(n-1)//2
        values = [profiles(tournament(n, i)) for i in range(1 << e)]
        for i in range(1 << e):
            for k in range(e):
                if not (i >> k & 1):
                    continue
                for x, y in zip(values[i], values[i ^ (1 << k)]):
                    assert x[:2] != y[:2] or x[2] == y[2]
                    total += 1
    print("rooted switches through order four", total)


def factor_wrapper(U, u, V):
    b = len(U) + len(V)
    target = 1 << b
    right = ((1 << len(V))-1) << len(U)
    rows = [row | right | (target if i != u else 0) for i, row in enumerate(U)]
    rows += [(row << len(U)) | target for row in V] + [1 << u]
    return tuple(rows), b


def check_two_inputs():
    bank = [tournament(n, mask) for n in range(1, 4)
            for mask in range(1 << (n*(n-1)//2))]
    checked = 0
    for U in bank:
        for u, data in enumerate(profiles(U)):
            for V in bank:
                rows, b = factor_wrapper(U, u, V)
                assert right_state(rows, b)[2] == data[5]*path_counts(V)[0][-1]
                checked += 1
    print("two-input product comparisons", checked)


def main():
    core_minimum()
    check_two_inputs()
    cores = [tournament(5, m) for m in (8, 10)]
    assert [profiles(rows)[4] for rows in cores] == [
        (9, 9, 1, 84, 15, 1, 1), (9, 9, 3, 84, 21, 1, 3)]
    square = {}
    for x, y in product(range(2), repeat=2):
        inner, _ = prepend(cores[y], (0,), 0)
        factor, b = factor_wrapper((0,), 0, inner)
        both, _ = prepend(cores[x], factor, b)
        square[x, y] = path_counts(both)[0][-1]
    assert square[1, 1] - square[1, 0] - square[0, 1] + square[0, 0] == 4
    print("two-switch mixed control", square)
    direct = 0
    for n in range(1, 5):
        for mask in range(1 << (n*(n-1)//2)):
            B = tournament(n, mask)
            for b in range(n):
                state = right_state(B, b)
                for bit, A in enumerate(cores):
                    rows, marked = prepend(A, B, b)
                    assert right_state(rows, marked) == update(state, bit)
                    direct += 1
    print("direct one-layer rooted comparisons", direct)

    seed = tournament(3, 2)  # Directed triangle.
    final = {}
    for bits in product(range(2), repeat=2):
        rows, b = seed, 0
        predicted = right_state(rows, b)
        for bit in bits:
            rows, b = prepend(cores[bit], rows, b)
            predicted = update(predicted, bit)
        assert right_state(rows, b) == predicted
        final[bits] = predicted[0]
    assert final[(0, 0)] + final[(1, 1)] == final[(0, 1)] + final[(1, 0)]
    print("two-layer directed-triangle heights", final)

    for k in range(2, 13):
        initial = right_state(seed, 0)
        losses = []
        h, r, s, d = initial
        for j in range(1, k+1):
            depth = k-j
            losses.append(2*9**depth*s + 54*d*((84**depth-9**depth)//75))
            h, r, s, d = update((h, r, s, d), 0)
        base = h
        assert all(9*x > 84*y for x, y in zip(losses, losses[1:]))
        for bits in product(range(2), repeat=k):
            state = initial
            for bit in bits:
                state = update(state, bit)
            assert state[0] == base-sum(b*l for b, l in zip(bits, losses))
    print("all additive switch patterns at depths 2 through 12 verified")


if __name__ == "__main__":
    main()
