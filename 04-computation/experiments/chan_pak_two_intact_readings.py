"""Cramer fibres, two Klein actions, and exact divisor weights."""
from collections import Counter
from math import gcd, prod


def factors(m):
    result = {}
    for p in range(2, m+1):
        while m % p == 0:
            result[p] = result.get(p, 0)+1
            m //= p
    return result


def frames(m):
    units = [t for t in range(m) if gcd(t, m) == 1]
    inversion, negation = set(), set()
    size = 0
    for r in units:
        for s in units:
            if gcd(r-s, m) != 1:
                continue
            for t in units:
                size += 1
                z = pow(t, -1, m)
                common = [(r, s, t), (s, r, z)]
                inversion.add(min(common + [(r, s, z), (s, r, t)]))
                negation.add(min(common + [(r, s, -t % m), (s, r, -z % m)]))
                h = (t-1)*pow(t*(r-s), -1, m)
                assert gcd(h, m) == gcd(t-1, m)
    phi = len(units)
    fac = factors(m)
    assert size == phi**2 * prod((p-2)*p**(a-1) for p, a in fac.items())
    assert 4*len(inversion)*phi == size*(phi+2**len(fac))
    assert 4*len(negation) == size
    print(m, len(inversion), size-len(inversion), len(negation))


def primitive_count(m, d, x, y, fac):
    if (x-y) % d:
        return 0
    value = d
    for p, a in fac.items():
        if x % p:
            continue
        if d % p**a == 0:
            value = value//p*(p-1)
        elif (x-y)//d % p == 0:
            return 0
    return value


def fibres(m):
    # k -> k+s*h reduces general r,s to s=0 with the same primitivity.
    fac = factors(m)
    cells = [(h, k) for h in range(m) for k in range(m) if gcd(h, k, m) == 1]
    for r in range(m):
        counts = Counter(((r*h+k) % m, k) for h, k in cells)
        d = gcd(r, m)
        for x in range(m):
            for y in range(m):
                assert counts[x, y] == primitive_count(m, d, x, y, fac)


def labels(m):
    fac = factors(m)
    weights = Counter(gcd(t-1, m) for t in range(m) if gcd(t, m) == 1)
    assert set(weights) == {d for d in range(1, m+1) if m % d == 0}
    for d, w in weights.items():
        sub = factors(d)
        def weight(p, a):
            j = sub.get(p, 0)
            if j == 0:
                return (p-2)*p**(a-1)
            if j == a:
                return 1
            return (p-1)*p**(a-j-1)
        assert w == prod(weight(p, a) for p, a in fac.items())
    middle = set(weights) - {1, m}
    n = sum(1 for d in middle if any(d % (p*p) == 0 for p in fac))
    balance = n == len(middle.intersection(fac))
    assert balance == (sorted(fac.values()) in ([1], [3], [1, 1, 2]))


if __name__ == "__main__":
    for m in (3, 5, 7, 11, 13, 17, 19, 25, 35, 49):
        frames(m)
    for m in (5, 7, 11, 25, 35, 49, 55, 125):
        fibres(m)
    for m in range(3, 502, 2):
        labels(m)
    print("All primitive fibres and odd divisor layers passed.")


def reciprocal_word(d, flip):
    coeff = {0: 1}
    for j in range(d):
        mid = 2 if flip >> j & 1 else 1
        coeff = {i + k*4**j: a*b for i, a in coeff.items()
                 for k, b in [(0, 1), (mid, -1), (3, 1)]}
    bit = 0
    w = []
    for i in range(4**d - 1):
        bit += coeff.get(i, 0)
        assert bit in (0, 1)
        w.append(bit)
    assert w[0] == 1 and w[-1] == 0
    return tuple(w)


def slots(w):
    n = len(w)
    inv = [sum(w[i]*(1-w[i+j]) for i in range(n-j)) for j in range(1, n)]
    def evaluate(z):
        return z**(n+1) + sum(c*z**(n-1-d)*((z+1)**d + (z-1)**d)
                              for d, c in enumerate(inv))
    return evaluate(1), evaluate(2), tuple(inv)


def zero():
    target = 21166166905825185409680679098653
    cert = [
        (59621025913, 10, [2, 2, 2, 3, 7, 1511, 234869]),
        (3858823763294077337, 3, [2, 2, 2, 11, 19, 137, 313, 34919, 1541317]),
        (target, 2, [2, 2, 23, 59621025913, 3858823763294077337])]
    proved = set()
    for p, base, fac in cert:
        assert prod(fac) == p-1 and pow(base, p-1, p) == 1
        for q in set(fac):
            if q not in proved:
                assert q < 2000000 and all(q % j for j in range(2, int(q**0.5)+2) if j < q)
            assert pow(base, (p-1)//q, p) != 1
        proved.add(p)
    for d in (2, 3):
        words = {reciprocal_word(d, i) for i in range(2**d)}
        assert len(words) == 2**d
        profiles = {slots(w) for w in words}
        assert len(profiles) == 1
        h, k, _ = profiles.pop()
        assert gcd(h, k) == (5 if d == 2 else 1)
    for multiplier, b, v in [(1, 9, 11), (7, 63, 77)]:
        w = tuple(int(c == "0") for c in bin(v-1)[2:][::-1])
        assert slots(w)[0] == b and 1+sum((1-x) << i for i, x in enumerate(w)) == v
        assert h*b + 2*k*v == multiplier*target
        print(len(words), "exact centered hits at", multiplier*target)


if __name__ == "__main__":
    zero()

