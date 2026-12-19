"""Exact checks for research/fermat-carry-moment-ranks.md, Python 3.10+."""
from itertools import combinations
from math import lcm, prod


def check(test, *where):
    if not test:
        raise AssertionError(where)


def v2(x):
    return (x & -x).bit_length() - 1


def factors(x):
    p = 2
    while p * p <= x:
        if x % p == 0:
            yield p
            while x % p == 0:
                x //= p
        p += 1 if p == 2 else 2
    if x > 1:
        yield x


def order3(p):
    check(list(factors(p)) == [p], "not a prime", p)
    R = p - 1
    for q in factors(R):
        while R % q == 0 and pow(3, R // q, p) == 1:
            R //= q
    return R


def multiplicity(bits):
    # Reduce the period polynomial mod X^A + 1, for A the 2-part of the length.
    A = 1 << v2(len(bits))
    fold = [0] * A
    for j, bit in enumerate(bits):
        fold[j % A] ^= bit
    word = int("".join(map(str, reversed(fold))), 2)
    if not word:
        return 0
    # Half-splitting finds its valuation at X+1 by divisibility by X^h+1.
    val = 0
    h = A // 2
    while h:
        lo = word & ((1 << h) - 1)
        hi = word >> h
        if hi == lo:
            val += h
            word = lo
        else:
            word = hi ^ lo
        h //= 2
    return A - val


def direct_rank(bits):
    rows = {}
    r = sum(x << j for j, x in enumerate(bits))
    for _ in bits:
        z = r
        while z and z.bit_length() in rows:
            z ^= rows[z.bit_length()]
        if z:
            rows[z.bit_length()] = z
        r = (r >> 1) | ((r & 1) << (len(bits) - 1))
    return len(rows)


def local(n, primes):
    k = 1 << n
    d = prod(primes)
    check(pow(2, k, d) == d - 1, "divisor", d)
    orders = [order3(p) for p in primes]
    R = lcm(*orders)
    h = v2(R)
    c, e, b = R, 0, 0
    if h and all(v2(order) == h for order in orders):
        j = min(h, n + 1)
        betas = []
        for p in primes:
            target = pow(3, R >> j, p)
            beta, = (w for w in range(1, 1 << j, 2)
                     if pow(2, w << (n + 1 - j), p) == target)
            betas.append(beta)
        b = j
        for beta in betas[1:]:
            if beta != betas[0]:
                b = min(b, v2(beta ^ betas[0]))
        c = R >> b
        e = (betas[0] % (1 << b)) << (n + 1 - b)
    # Check return and minimality independently, without the label formula.
    H = {pow(2, a, d): a for a in range(2 * k)}
    check(len(H) == 2 * k and H[pow(3, c, d)] == e, "orientation", d)
    for q in factors(c):
        check(pow(3, c // q, d) not in H, "earlier return", d, q)
    cycle_count, rem = divmod(prod(p - 1 for p in primes), 2 * k * c)
    check(rem == 0)
    charge = e * cycle_count % 2
    check(charge == (len(primes) == 1 and d % 12 == 5), "charge", d)
    return R, c, e, b


def moments(n, primes):
    k = 1 << n
    d = prod(primes)
    R, c, e, _ = local(n, primes)
    length = R // 2 if e else R
    A = 1 << v2(length)
    check(length <= 300000)
    P = (1 << k) + 1
    # Direct middle-third tests, folded in time before Pascal transformation.
    words = [0] * A
    r = 1
    for j in range(length):
        x = r
        w = 0
        for l in range(k):
            if d < 3 * x < 2 * d:
                w |= 1 << l
            x = 2 * x % d
        t = r * (P // d)
        diff = (t - 1) ^ (3 * t % P - 1)
        check(int(f"{diff:0{k}b}"[::-1], 2) == (w >> 1) | ((w & 1) << (k-1)),
              "spatial update", n, j)
        words[j % A] ^= w
        r = 3 * r % d
    check(r == (d - 1 if e else 1))
    profile = []
    a = 1 << v2(c)
    for s in range(k):
        mask = sum(1 << l for l in range(k) if l & s == s)
        bits = [(w & mask).bit_count() % 2 for w in words]
        mu = multiplicity(bits)
        if n == 3:
            check(mu == direct_rank(bits), "Hankel", s)
        if e:
            z = 1 << v2(e)
            bound = a * (1 + s // z)
            check(mu <= bound and (mu == bound) == ((s + 1) % z == 0), d, s)
        else:
            check(mu < a, d, s)
        profile.append(mu)
    print(f"F{n} d={d} c={c} e={e} mu_0={profile[0]} mu_last={profile[-1]}")


def composite_unit():
    # F5 has a long unit orbit. Fold the padded binary words before taking
    # time differences, then undo the one spatial shift of the carry identity.
    P = (1 << 32) + 1
    R, c, e, _ = local(5, [641, 6700417])
    check(R == c == 11167360 and e == 0)
    A = 1 << v2(R)
    fold = [0] * A
    r = 1
    for j in range(R):
        fold[j % A] ^= r - 1
        r = 3 * r % P
    check(r == 1)
    words = []
    for j in range(A):
        diff = fold[j] ^ fold[(j + 1) % A]
        w = int(f"{diff:032b}"[::-1], 2)
        words.append(((w << 1) | (w >> 31)) % (1 << 32))
    profile = []
    for s in range(32):
        mask = sum(1 << l for l in range(32) if l & s == s)
        mu = multiplicity([(w & mask).bit_count() % 2 for w in words])
        check(mu < A)
        profile.append(mu)
    check(profile[0] == 124)
    print(f"F5 unit c={c} e={e} mu_0={profile[0]} mu_last={profile[-1]}")


def blocks(n, primes):
    k = 1 << n
    P = (1 << k) + 1
    D = k - n - 1
    N = 1 << D
    B = 1 + (1 << (k // 2))
    check(prod(primes) == P)
    R = local(n, primes)[0]
    prime = len(primes) == 1

    def phi(x):
        return (x - 1).bit_count() % 2

    def colors(x):
        return phi(x), phi(x) ^ phi(B * x % P)

    def samples(h, length, base):
        a, b = [], []
        step = pow(base, 1 << h, P)
        x = 1
        f, g = colors(x)
        for _ in range(length):
            x = x * step % P
            y, z = colors(x)
            a.append(f ^ y)
            b.append(g ^ z)
            f, g = y, z
        return a, b

    bound = min(n + 2, D - 1)
    prev = None
    for h in range(0 if prime else bound, bound + 1):
        length = (N if prime else R) >> h
        a, b = samples(h, length, 3)
        check((a, b) == samples(h, length, 3 * pow(4, -1, P)), "Collatz")
        if prev:
            for old, new in zip(prev, (a, b)):
                check(new == [x ^ y for x, y in zip(old[::2], old[1::2])], "Rule 90")
        prev = a, b
        if prime:
            m = length // 2
            check(b[:m] == b[m:] and multiplicity(b[:m]) == m)
            check(multiplicity(a) == length)
        else:
            check(length < N >> (h + 1) and length % 2 == 1)
            check(sum(a) % 2 == sum(b) % 2 == multiplicity(a) == multiplicity(b) == 0)
    end = samples(D - 1, 1 if prime else (R >> v2(R)), 3)[1]
    check(end[0] == 1 and (0 in end) != prime)
    print(f"F{n} final C starts with {end[0]}, first zero "
          f"{end.index(0) if 0 in end else 'absent'}")


if __name__ == "__main__":
    for n, primes in [(3, [257]), (4, [65537]), (5, [641, 6700417])]:
        blocks(n, primes)
        for p in primes:
            moments(n, [p])
    composite_unit()
    moments(6, [274177])
    small = [114689, 26017793, 63766529, 190274191361]
    for pair in combinations(small, 2):
        print(f"F12 pair {pair} common bits {local(12, pair)[3]}")
