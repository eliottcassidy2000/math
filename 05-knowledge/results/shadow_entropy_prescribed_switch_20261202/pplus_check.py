"""Recover square-clock digit counts from parent occupancies."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def signed(n, p):
    n %= p
    return min(n, p-n)


def quot(x, p):
    return (pow(x, p-1, p*p)-1)//p


def parent_values(p):
    m = (p-1)//2
    for a in range(2, p):
        parents = [signed(pow(a, i, p), p) for i in range(m)]
        if len(set(parents)) == m:
            return parents, [quot(x, p) for x in parents]
    raise AssertionError("no parent generator")


def circular_inverse(hist, p):
    """Finite-field inverse of the p-digit circular convolution."""
    q = 1
    while True:
        q += p
        if q <= p+1 or not prime(q):
            continue
        for a in range(2, q):
            root = pow(a, (q-1)//p, q)
            if root != 1:
                break
        powers = [pow(root, t, q) for t in range(p)]
        freq = [sum(v*powers[t*j % p] for j, v in enumerate(hist)) % q for t in range(p)]
        if all(freq):
            break
    reciprocal = [pow(v, -1, q) for v in freq]
    inv = [pow(p, -1, q)*sum(v*powers[-j*t % p] for t, v in enumerate(reciprocal)) % q
           for j in range(p)]
    assert [sum(hist[d]*inv[(j-d) % p] for d in range(p)) % q for j in range(p)] == [1]+[0]*(p-1)
    return q, inv


def normalized_child_set(speeds, p):
    """Translate all speed digits so their sum is zero, preserving parents."""
    s = sum(quot(v, p) for v in speeds) % p
    u = 1+p*s  # Q(1+p*s) = -s and there are p+1 selected speeds.
    return {signed(v*u, p*p) for v in speeds}


def literal_inverse(counts, parents, f, p):
    """Exact rational solve for the full labeled assignment at small primes."""
    m, size = len(f), len(f)*p
    rows = []
    for y in range(m):
        e = sum(n*f[(i+y) % m] for i, n in enumerate(counts)) % p
        for j in range(p):
            eq = [0]*(size+1)
            for i in range(m):
                eq[i*p+(f[(i+y) % m]-j) % p] = 1
            eq[-1] = 1 + int(e == j)
            rows.append(list(map(Fraction, eq)))
    for i, n in enumerate(counts):
        eq = [0]*(size+1)
        eq[i*p:(i+1)*p] = [1]*p
        eq[-1] = n
        rows.append(list(map(Fraction, eq)))
    for k in range(size):
        pivot = next(z for z in range(k, len(rows)) if rows[z][k])
        rows[k], rows[pivot] = rows[pivot], rows[k]
        v = rows[k][k]
        rows[k] = [a/v for a in rows[k]]
        for z in range(len(rows)):
            d = rows[z][k]
            if z != k and d:
                rows[z] = [a-d*b for a,b in zip(rows[z], rows[k])]
    if any(row[-1] for row in rows[size:]):
        return None
    values = [row[-1] for row in rows[:size]]
    if any(x not in (0, 1) for x in values):
        return None
    index = {x:i for i,x in enumerate(parents)}
    return {v for v in range(1,p*p//2+1) if v % p and
            values[index[signed(v,p)]*p+quot(v,p)]}


def small_controls():
    p = 5
    parents, f = parent_values(p)
    units = [v for v in range(1, p*p//2+1) if v % p]
    actual = {}
    for sample in combinations(units, p+1):
        if any(not any(signed(t*v,p*p) <= (p-1)//2 for v in sample) for t in units):
            continue
        n = tuple(sum(signed(v,p) == a for v in sample) for a in parents)
        normalized = normalized_child_set(sample,p)
        assert n not in actual or actual[n] == normalized
        actual[n] = normalized
    for a in range(1, p+1):
        n = a, p+1-a
        assert literal_inverse(n, parents, f, p) == actual.get(n)
    assert actual[(3,3)] == normalized_child_set((1,3,4,6,7,8), p)
    print("p=5 literal occupancy profiles and normalized speeds", sorted(actual.items()))


def involutive_six(p):
    """All labeled six-parent profiles invariant under the parent half-turn."""
    _, f = parent_values(p)
    m = len(f)
    assert m % 2 == 0
    L = m//2
    hist = [f.count(j) for j in range(p)]
    q, inv = circular_inverse(hist, p)
    # Passing is tested in the entire projected integer equation. The zeroth
    # convolution is p+1 and there are at most six speeds at each digit.
    pair = [(a+f[i+L]) % p for i,a in enumerate(f[:L])]
    tested = passed = classes = 0
    for I in combinations(range(L), 3):
        copies = {tuple(sorted((i+d) % L for i in I)) for d in range(L)}
        if I != min(copies):
            continue
        classes += 1
        a, b, c = I
        # e_y = x(pair_a-pair_c) + y(pair_b-pair_c) + ((p+1)/2)pair_c.
        ax = [(pair[(j+a) % L]-pair[(j+c) % L]) % p for j in range(L)]
        by = [(pair[(j+b) % L]-pair[(j+c) % L]) % p for j in range(L)]
        cn = [(p+1)//2*pair[(j+c) % L] % p for j in range(L)]
        for x in range(1, (p+1)//2-1):
            e0 = [(x*dx+v) % p for dx,v in zip(ax,cn)]
            for y in range(1, (p+1)//2-x):
                tested += len(copies)
                e = [(v+y*dy) % p for v,dy in zip(e0,by)]
                reconstructed = []
                for j in range(p):
                    value = (1+2*sum(inv[(j-k) % p] for k in e)) % q
                    if value > 6:
                        break
                    reconstructed.append(value)
                if len(reconstructed) == p and sum(reconstructed) == p+1:
                    # Verify the surviving integer vector over the integers.
                    target = Counter(e+e)
                    if all(sum(hist[k]*reconstructed[(j-k) % p] for k in range(p))
                           == m+target[j] for j in range(p)):
                        passed += len(copies)
    expected = L*(L-1)*(L-2)//6 * ((p-1)//2)*((p-3)//2)//2
    # x+y+z=(p+1)/2 with x,y,z>=1.
    assert tested == expected
    return q, classes, tested, passed



def dense_profiles(p):
    """All occupancies at least two, with the two extra parents up to symmetry."""
    _, f = parent_values(p)
    m = len(f)
    hist = [f.count(j) for j in range(p)]
    q, inv = circular_inverse(hist, p)
    survivors = []
    for g in range(m//2+1):
        # Omitting the uniform 2*sum(f) just translates the digit histogram.
        e = [(v+f[(i+g) % m]) % p for i,v in enumerate(f)]
        recovered = []
        for j in range(p):
            count = (1+sum(inv[(j-k) % p] for k in e)) % q
            if count > m:
                break
            recovered.append(count)
        if len(recovered) == p and sum(recovered) == p+1:
            extra = Counter(e)
            if all(sum(hist[k]*recovered[(j-k) % p] for k in range(p))
                   == m+extra[j] for j in range(p)):
                survivors.append(g)
    return m//2+1, survivors


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=113,
                        help="upper prime for the six-parent symmetry test (starts at 73)")
    parser.add_argument("--singleton-through", type=int, default=2000)
    parser.add_argument("--dense-through", type=int, default=509,
                        help="upper prime in the all-parent, minimum-occupancy-two test")
    args = parser.parse_args()
    small_controls()
    checked = 0
    for p in range(5, args.singleton_through+1, 2):
        if not prime(p):
            continue
        census = Counter(quot(a,p) for a in range(1, (p+1)//2))
        assert 1 in census.values(), ("no unique Fermat quotient", p)
        checked += 1
    print("primes with a singleton quotient", checked, "through", args.singleton_through)
    assert dense_profiles(5)[1] == [0, 1]
    assert dense_profiles(13)[1] == [0, 1, 2, 3]
    prime_count = profile_count = 0
    for p in range(73, args.dense_through+1, 2):
        if prime(p):
            cases, survivors = dense_profiles(p)
            assert not survivors, (p, survivors)
            prime_count += 1
            profile_count += cases
    print("minimum two children per parent", prime_count, "primes,", profile_count, "profiles")
    for p in range(73, args.through+1, 4):
        if prime(p):
            result = involutive_six(p)
            print(p, *result, flush=True)
            assert result[-1] == 0


if __name__ == "__main__":
    main()
