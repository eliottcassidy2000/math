"""A full set of residues with one independent correction at every site.

Only certified ordinal profiles are used. Counts below refer to marked
addresses in this construction, with no claim about isomorphism classes.
"""
from functools import reduce
from math import comb, gcd
from torus_exterior_hits import C, K, join, port, word

A, B = word(12, 202), word(12, 2405)
cores = [C, C[:-1]+(42,)]


def make(i, bit):
    return reduce(join, [word(1, 0)]+[A]*i+[cores[bit]]+[B]*(64-i)+[word(1, 1)])


def catalog():
    assert join(A, C)[3] == join(C, B)[3]
    table = [tuple(make(i, bit) for bit in range(2)) for i in range(65)]
    assert len({(x[0], x[1], x[3]) for x, _ in table}) == 1
    for i, (x, y) in enumerate(table):
        assert x[:6] == y[:6] and y[6] == x[6]+2
        assert x[0] == 65 and x[1] == 976 << 770 and x[4:6] == (0, 0)
        assert x[2] % 65 == (24+9*i) % 65
        assert x[3] % 65 == 37
    print("sites, lifts, two-cover bits", len(table), 2*len(table), table[0][0][1].bit_length())
    return table


def check_pairs(table):
    # Verify every residue of the slope, and all four choices per address.
    seen, free = set(), set()
    for left in table:
        for right in table:
            g, f, p, *_ = join(left[0], right[0])
            beta = p*pow(f, -1, g) % g
            seen.add(beta)
            b, v = port(left[0], right[0])
            assert (b-beta*v) % (g//5) == 0 and gcd(v, 65) == 1
            free.add(v)
            for n in (0, 1):
                for m in (0, 1):
                    assert port(left[n], right[m]) == (b-2*(g//5)*(n+m), v)
    assert len(free) == 1 and len(seen) == 65**2
    print("two-site slopes, V count", len(seen), len(free))


def fiber(table, init, tail, d, v, target):
    D = 65**d
    base = target*pow(v, -1, D//5) % (D//5)
    result = []
    for lift in range(5):
        remaining = (base+lift*(D//5))*init[1]-init[2]
        digits = []
        m = D
        for i in range(d):
            num = remaining*table[0][0][1]
            slot = (num-24)*pow(9, -1, 65) % 65
            digit = table[slot][0]
            assert (num-digit[2]) % 65 == 0
            remaining = ((num-digit[2]) % m)//65
            m //= 65
            digits.append(digit)
        high, free = port(init, *digits, tail)
        assert free == v
        r, rem = divmod(high-target, 2*(D//5))
        assert rem == 0
        result.append(comb(d, r) if 0 <= r <= d else 0)
    return sum(result)


def run(table, d, modulus):
    # Use a fixed initial word ending untagged and a nonempty suffix.
    init, tail = word(10, 702), word(5, 9)
    sites = [table[(17*i+11) % 65] for i in range(d)]
    pre = reduce(join, [init]+[s[0] for s in sites])
    D, f, p = pre[:3]
    assert D == 65**d and pre[4] == init[4] == 0
    high, v = port(pre, tail)
    step = 2*(D//5)
    assert gcd(v, 65) == 1
    middle = d//2
    target = high-middle*step
    assert (target*f-p*v) % (D//5) == 0
    for i in range(d):
        # Check the recovered digit against the full table modulo 65.
        x = sites[i][0]
        assert sum((x[2]-y[0][2]) % 65 == 0 for y in table) == 1
    quotients = []
    for k in range(d+1):
        b, vv = port(init, *(s[int(i < k)] for i, s in enumerate(sites)), tail)
        assert (b, vv) == (high-k*step, v)
        if (b-target) % (2*modulus*D) == 0:
            quotients.append((b-target)//(2*modulus*D))
    assert quotients == list(range(middle//(5*modulus),
                                    -((d-middle)//(5*modulus))-1, -1))
    assert (target-(high+step)) % step == (target-(high-(d+1)*step)) % step == 0
    assert all(not 0 <= (high-y)//step <= d for y in (high+step, high-(d+1)*step))
    assert fiber(table, init, tail, d, v, target) == comb(d, middle)
    for y in (high+step, high-(d+1)*step):
        assert fiber(table, init, tail, d, v, y) == 0
    print("d, B, quotients, centered marked hits", d, modulus, quotients, comb(d, middle))
    print("empty fibers one step beyond either end", 2)


if __name__ == "__main__":
    letters = catalog()
    check_pairs(letters)
    run(letters, 13, 1)
    run(letters, 75, 7)
    print("changes for one quotient unit at full K", 5*K)
