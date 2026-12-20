"""Rotation gaps at the far edge of the predecessor tripling window."""
from math import isqrt, lcm

PERIODS = (720, 5040, 65520)
PHASES = range(33, 45)
# h = -1 through 257. Bit number h+1.
WIDTH = 259
FULL = (1 << WIDTH)-1


def check(v):
    if not v:
        raise AssertionError("rotation gap check failed")


def path():
    v = 27
    out = {1}
    while v != 1:
        out.add(v)
        v = 3*v+1
        v //= v & -v
    check(len(out) == 42)
    return out


def primes(r):
    return [p for p in range(5, 20000, 2)
            if pow(2, r, p) == pow(3, r, p) == 1
            and all(p%i for i in range(3, isqrt(p)+1, 2))]


def fixed_primes(r):
    return [p for p in range(3, 20000, 2)
            if pow(2, r, p) == 1 and all(p%i for i in range(3, isqrt(p)+1, 2))]


def data(n, p):
    X = pow(2, 1 << (n-1), p)
    P = (X*X+1) % p
    inv = pow(P, -1, p)
    # For h from -1 to 257, test (h+shift)P for being square.
    roots = {a*a*inv % p for a in range(p)}
    period = sum(1 << v for v in roots)
    bits = period
    used = p
    while used < WIDTH+p:
        bits |= bits << used
        used *= 2
    masks = [(bits >> ((i-1) % p)) & FULL for i in range(p)]
    return p, X, inv, masks


def fixed(n, labels, prime_sets):
    # Low range j, with D=0, using every j modulo R.
    # High range j=m-beta, with exact D=floor(b^2/2^beta).
    base = PERIODS[0]
    table = [data(n, p) for p in reversed(prime_sets[0])]
    shifts = [(p, [(X+d)*inv % p for d in (-1, 1)], masks,
               [pow(2, j, p) for j in range(base)]) for p, X, inv, masks in table]
    survivors = []
    for b in labels:
        B = b*b
        for s in (-1, 1):
            for d in (0, 1):
                valid = [FULL ^ 2]*base
                for p, coeff, masks, powers in shifts:
                    a = s*B*coeff[d] % p
                    valid = [v & masks[w*a % p] if v else 0 for v, w in zip(valid, powers)]
                    if not any(valid):
                        break
                for j, v in enumerate(valid):
                    if v:
                        survivors.append((b, s, 2*d-1, j, 0, v))
        for beta in range(1, B.bit_length()):
            D = B >> beta
            for s in (-1, 1):
                for delta in (-1, 1):
                    v = FULL
                    if -1 <= s*D <= 257:
                        v ^= 1 << (s*D+1)
                    for p, X, inv, masks in table:
                        Y = B*X*pow(2, -beta, p) % p
                        v &= masks[(s*(Y*(X+delta)*inv-D)) % p]
                        if not v:
                            break
                    if v:
                        survivors.append((b, s, delta, -beta, D, v))
    counts = []
    for i in range(3):
        counts.append(sum(v.bit_count() for *_, v in survivors))
        if i == 2 or not survivors:
            break
        more = set(prime_sets[i+1]) - set(prime_sets[i])
        table = [data(n, p) for p in sorted(more)]
        new = []
        for b, s, delta, j, D, v in survivors:
            for t in ([j] if j < 0 else range(j, PERIODS[i+1], PERIODS[i])):
                w = v
                for p, X, inv, masks in table:
                    Y = b*b*pow(2, t, p)*(X if t < 0 else 1) % p
                    w &= masks[s*(Y*(X+delta)*inv-D) % p]
                    if not w:
                        break
                if w:
                    new.append((b, s, delta, t, D, w))
        survivors = new
    if survivors:
        print("example", survivors[0])
    check(not survivors)
    return counts+[0]*(3-len(counts))


def growing(n, prime_sets):
    # beta=1..8, B=9^t.  The error bound uses B<=X.
    counts = []
    states = [(s,d,beta,0,FULL) for s in (-1,1)
              for d in (-1,1) for beta in range(1,9)]
    for i, R in enumerate(PERIODS):
        more = sorted(set(prime_sets[i])-set(prime_sets[i-1] if i else []))
        table = [data(n,p) for p in reversed(more)]
        new = []
        for s, delta, beta, t0, v in states:
            m = 1 << beta
            step = lcm(PERIODS[i-1]//2, max(1, m//8)) if i else 1
            length = lcm(R//2, max(1, m//8))
            check(pow(9, length, m) == 1)
            for t in range(t0, length, step):
                w = v
                residue = pow(9,t,m)
                for p, X, inv, masks in table:
                    a = s*pow(m,-1,p)*(residue+pow(9,t,p)*(delta*X-1)*inv)
                    w &= masks[a % p]
                    if not w:
                        break
                if w:
                    new.append((s,delta,beta,t,w))
        states = new
        counts.append(sum(v.bit_count() for *_,v in states))
    check(not states)
    return counts


def controls():
    # Independent direct integer checks on the low and high rotations
    # at the two small primes, outside the theorem's n range.
    for n in (3, 4):
        m = 1 << (n-1)
        X = 1 << m
        P = X*X+1
        y = pow(3, (P-1)//(16*m), P)
        hits = 0
        for i in range(m):
            u = y*(1 << i) % P
            s, delta, j = next((s, d, j) for j in range(m)
                               for s in (-1, 1) for d in (-1, 1)
                               if (u*u-s*(X+d)*(1 << j)) % P == 0)
            for b in (1, 3, 9, 27):
                B = b*b
                Y = B << j
                r = min(b*u % P, -b*u % P)
                q, rem = divmod(r*r-s*Y*(X+delta), P)
                check(rem == 0 and q)
                D = Y//X
                h = q+s*D
                if not -1 <= h <= 257:
                    continue
                for p in (3, 7, 11, 13, 19, 31):
                    _, _, inv, masks = data(n, p)
                    shift = s*(Y*(X+delta)*inv-D) % p
                    check((masks[shift] >> (h+1)) & 1)
                hits += 1
        print("small control n, retained quotients", n, hits)


if __name__ == "__main__":
    controls()
    labels = sorted(path() | {27*v for v in path()} | {3**t for t in range(129)})
    print("labels",len(labels))
    sets = [fixed_primes(r) for r in PERIODS]
    sets2 = [primes(r) for r in PERIODS]
    print("fixed and moving sieve sizes",list(map(len,sets)),list(map(len,sets2)))
    for r in PERIODS:
        check(pow(2,32,r)==pow(2,44,r))
    for n in PHASES:
        print(n, fixed(n, labels, sets), growing(n, sets2), flush=True)
