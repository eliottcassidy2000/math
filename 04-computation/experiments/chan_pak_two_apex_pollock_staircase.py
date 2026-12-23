"""Simultaneous ordinary-height digits with a prescribed exact one-edge gain."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm

from chan_pak_free_two_apex_exact_successors import (
    address, block, chain, check, formula, pair, prescribe,
)

BASIS = (1, 2, 3, 4, 6, 9)
STATES = tuple(product(range(2), range(3), range(2)))


def bar(w):
    return tuple(3-d for d in reversed(w))


def interpolation():
    # Coefficients of the polynomials dual to the evaluations at the six bases.
    rows = []
    for b in BASIS:
        z = [Fraction(1, b)]
        for c in BASIS:
            if c != b:
                z = [(u-c*v)/(b-c) for u, v in zip([0]+z, z+[0])]
        rows.append(z)
    den = lcm(*(a.denominator for row in rows for a in row))
    inv = [tuple(int(a*den) for a in row) for row in rows]
    for b, row in zip(BASIS, inv):
        for c in BASIS:
            check(sum(x*c**i for i, x in enumerate(row, 1)) == den*(b == c))
    return den, inv


DEN, INV = interpolation()


def parts(a):
    if not a:
        return 2, 21, (1,), (1,)
    E = 45*a*(3*a+1)//2-1
    w, b = prescribe(E)
    return E, b, w+(0, 0, 1), w+(0, 1)


def prefixes(a):
    if not a:
        for k in range(6):
            for w in product(range(4), repeat=k):
                yield (3, 3)+w
    else:
        for c in range(1, 7001):
            yield address(44*c, 149*c)


def kernels(b, left, right):
    # Leave the common outer prefix and its reflection unevaluated.
    result = []
    for flip in (False, True):
        A, B = (b, 13) if flip else (13, b)
        values = []
        for n in range(1, 7):
            sparse = []
            for i in STATES:
                z = chain({i: 1}, (0,)*n+left, flip)
                nxt = Counter()
                for st, c in z.items():
                    for j, d in block(A, B, *st).items():
                        nxt[j] += c*d
                out = chain(nxt, bar(right)+(3,)*n, flip)
                sparse.extend((i, j, d) for j, d in out.items() if d)
            values.append(sparse)
        result.append(values)
    return result


def transition(d, flip):
    return {i: chain({i: 1}, (d,), flip) for i in STATES}


TRANS = {(d, f): transition(d, f) for d in range(4) for f in (False, True)}


def coefficients(K, prefix):
    readings = [0]*6
    for flip in (False, True):
        z = chain({(0, 2, 0): 1}, prefix, flip)
        # Acceptance for H_minus. Apply the transposed transitions backward.
        y = {(m, h, p): int(not m and (h == 0 or h == 2 and flip))
             for m, h, p in STATES}
        for d in prefix:
            y = {i: sum(c*y[j] for j, c in row.items())
                 for i, row in TRANS[3-d, flip].items()}
        for t, matrix in enumerate(K[flip]):
            readings[t] += sum(z[i]*y[j]*c for i, j, c in matrix)
    A = tuple(sum(x*y for x, y in zip(readings, row)) for row in INV)
    g = gcd(*A, DEN)
    e = DEN//g
    check(gcd(e, 3*23*61) == 1)
    return tuple(a//g for a in A), e


def readings(A, e, modulus, count):
    inv = pow(e, -1, modulus)
    z = [a*inv*pow(b, 6, modulus) % modulus for a, b in zip(A, BASIS)]
    ans = []
    for _ in range(count):
        ans.append(sum(z) % modulus)
        z = [x*b % modulus for x, b in zip(z, BASIS)]
    return ans


def residue(A, e, n, modulus, ternary=False):
    # Only the 3-unit bases are needed to solve the ternary branch.
    return sum(x*pow(b, n, modulus) for x, b in zip(A, BASIS)
               if not ternary or b % 3)*pow(e, -1, modulus) % modulus


def lift(A, e, starts, precision, target, exponents):
    """Return a length and period realizing target modulo the three powers."""
    alpha, beta, gamma = exponents
    n, period = 0, 1
    for p, start, step, depth, goal in (
            (3, starts[0], 6, 2 if precision == 9 else 3, alpha),
            (23, starts[1], 11, 1, beta), (61, starts[2], 60, 1, gamma)):
        for k in range(depth, goal):
            m = p**(k+1)
            winners = [start+u*step for u in range(p)
                       if residue(A, e, start+u*step, m, p == 3) == target % m]
            check(len(winners) == 1)
            start = winners[0]
            step *= p
        g = gcd(step, period)
        check((start-n) % g == 0)
        u = ((start-n)//g*pow(period//g, -1, step//g)) % (step//g)
        n += u*period
        period *= step//g
    minimum = max(1, alpha)
    if n < minimum:
        n += (1+(minimum-1-n)//period)*period
    modulus = 3**alpha*23**beta*61**gamma
    for length in (n, n+period):
        check(residue(A, e, length, modulus) == target % modulus)
    return n, period


def complete(a, target=None, exponents=(8, 3, 2)):
    E, mask, left, right = parts(a)
    K = kernels(mask, left, right)
    precision = 27 if a else 9
    missing = precision*23*61
    union = [[0]*23 for _ in range(precision)]
    for number, prefix in enumerate(prefixes(a), 1):
        A, e = coefficients(K, prefix)
        if number <= 4 or number % 137 == 0:
            for n in (1, 7, 13):
                L = prefix+(0,)*n
                P, Q = L+left, L+right
                h, k = pair(P, Q, mask)
                check(h-k == E == formula(P, Q, mask))
                check(sum(x*b**n for x, b in zip(A, BASIS)) == k*e)
        z = readings(A, e, 3*precision, 12)
        good = [j for j in range(6)
                if (z[j+6]-z[j]) % precision == 0 and z[j+6] != z[j]]
        if not good:
            continue
        x = readings(A, e, 23**2, 22)
        y = readings(A, e, 61**2, 120)
        if target is not None:
            for j in good:
                if z[j] % precision != target % precision:
                    continue
                u = next((i for i in range(11)
                          if x[i] % 23 == target % 23 and x[i] != x[i+11]), None)
                v = next((i for i in range(j, 60, 6)
                          if y[i] % 61 == target % 61 and y[i] != y[i+60]), None)
                if u is not None and v is not None:
                    n, period = lift(A, e, (6+j, 6+u, 6+v), precision, target, exponents)
                    return prefix, n, period
            continue
        X = {v % 23 for j, v in enumerate(x[:11]) if v != x[j+11]}
        for j in good:
            # l modulo 6 is determined by l modulo 60.
            Y = 0
            for t in range(j, 60, 6):
                if y[t] != y[t+60]:
                    Y |= 1 << (y[t] % 61)
            row = union[z[j] % precision]
            for i in X:
                old = row[i]
                row[i] |= Y
                missing -= row[i].bit_count()-old.bit_count()
        if not missing:
            check(all(m == (1 << 61)-1 for row in union for m in row))
            print("gain", E, "prefixes", number, "covered", precision*23*61)
            return
    raise ArithmeticError((E, missing))


def direct_modular_pair(a, prefix, n, modulus):
    # Independent of the six evaluations. Power both runs on the gap states.
    _, b, left, right = parts(a)

    def power(z, digit, flip):
        def push(row, matrix):
            out = Counter()
            for i, weight in row.items():
                for j, c in matrix[i].items():
                    out[j] += weight*c
            return {j: c % modulus for j, c in out.items()}

        matrix = TRANS[digit, flip]
        length = n
        while length:
            if length & 1:
                z = push(z, matrix)
            matrix = {i: push(row, matrix) for i, row in matrix.items()}
            length //= 2
        return z

    answers = [0, 0]
    for flip in (False, True):
        A, B = (b, 13) if flip else (13, b)
        z = chain({(0, 2, 0): 1}, prefix, flip)
        z = chain(power(z, 0, flip), left, flip)
        nxt = Counter()
        for i, c in z.items():
            for j, weight in block(A, B, *i).items():
                nxt[j] += weight*c
        z = chain(nxt, bar(right), flip)
        z = chain(power(z, 3, flip), bar(prefix), flip)
        for (m, h, _), c in z.items():
            for sign in (0, 1):
                if not m and (h == 0 or h == 2 and flip == sign):
                    answers[sign] += c
    return tuple(x % modulus for x in answers)


def main():
    for p, h in ((23, 11), (61, 60)):
        check(all(pow(b, h, p) == 1 for b in BASIS))
        check(all(pow(2, i, p) != 1 for i in range(1, h)))
        check(pow(2, h, p*p) != 1)
    for a in (0, 3, 10, 31):
        complete(a)
    # A joint example with corrected lower targets 23 -> 209 -> 1881.
    for a, z in ((0, 61), (3, 23), (10, 209), (31, 1881)):
        prefix, n, period = complete(a, z)
        m = 3**8*23**3*61**2
        for length in (n, n+period):
            check(direct_modular_pair(a, prefix, length, m) == ((z+parts(a)[0]) % m, z % m))
        print("lift", a, z, ''.join(map(str, prefix)), n, period)


if __name__ == '__main__':
    main()
