"""Check the valuation gate, a 26-bit witness, and forward collision brackets."""
from collections import Counter
from check_inverse_derivatives import collatz, parity_table


def itinerary(n, steps):
    word = 0
    for i in range(steps):
        word |= (n % 2) << i
        n = collatz(n)
    return word, n


def counts(entries, d):
    merged, unresolved = Counter(), Counter()
    for x, (p, t) in enumerate(entries):
        q, u = entries[x ^ d]
        bucket = merged if t == u and p.bit_count() == q.bit_count() else unresolved
        bucket[p ^ q] += 1
    return merged, unresolved


def gate(m, t, j):
    if m % 2 or t % 2 or j < 2:
        return False
    z = -(3**(m+1) + 1)//4
    return itinerary(z, j-2)[1] == -1


def offset(word):
    value = 0
    for j in range(word.bit_length()):
        if word >> j & 1:
            value = 3*value + (1 << j)
    return value


def specific_witness():
    k, j = 6, 19
    raw_prefix = 63
    q, t = itinerary(raw_prefix, k)
    m = q.bit_count()
    assert (m, t) == (6, 728)
    assert not gate(m, t, 18) and gate(m, t, j)
    z = -(3**(m+1) + 1)//4
    middle = itinerary(z + (1 << (j-2)), j-1)[0]
    word_even = (middle << 1) | (1 << j)
    modulus = 1 << (j+1)
    even = -offset(word_even) * pow(3, -word_even.bit_count(), modulus) % modulus
    high = (even-t)//2 * pow(3, -m, modulus//2) % (modulus//2)
    x = raw_prefix + (high << (k+1))
    w, endpoint = itinerary(x, k+j+1)
    v, other = itinerary(x ^ (1 << k), k+j+1)
    assert w ^ v == (1 << k) * (1 + (1 << j))
    assert endpoint == other and w.bit_count() == v.bit_count()
    return x, x ^ (1 << k), endpoint


def main():
    for r in range(2, 12):
        table = parity_table(r)
        for k in range(r-1):
            j = r-k-1
            merged, _ = counts(table, 1 << k)
            allowed = sum(gate(q.bit_count(), t, j) for q, t in parity_table(k))
            assert merged[(1 << k) * (1 + (1 << j))] == 2*allowed
    table = parity_table(16)
    for d, expected in ((1, (358075252, 358683000)), (2, (91084536, 92178784))):
        a, b = counts(table, d)
        lower = sum(c*c for c in a.values())
        upper = lower + sum(c*c for c in b.values())
        assert (lower, upper) == expected
    print("All power-of-two input / two-bit output atoms checked through joint depth 11.")
    print("26-bit separation-19 witness (two raw addresses, common tail):", specific_witness())
    print("Forward brackets for edits 1 and 2 exactly verified at depth 16.")


if __name__ == "__main__":
    main()
