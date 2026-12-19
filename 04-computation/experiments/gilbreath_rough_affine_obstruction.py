"""Exact controls for affine copies of true prime blocks in a rough sieve."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm, prod


def check(value):
    if not value:
        raise ArithmeticError("failed affine roughness check")


def primes(n):
    mark = bytearray([1]) * (n+1)
    mark[:2] = bytes(2)
    for d in range(2, isqrt(n)+1):
        if mark[d]:
            mark[d*d::d] = bytes((n-d*d)//d+1)
    return [i for i in range(2, n+1) if mark[i]]


def affine(x, z, cut):
    base = primes(2*x)
    pset = set(base)
    labels = [p for p in base if p > x and not (cut and p % z == 1)]
    qs = primes(z)
    w = prod(qs)
    inside = range(labels[0]+1, labels[-1])
    rough = [t for t in inside if gcd(t, w) == 1 and t not in pset]
    touched = tested = 0
    losses = set()
    for a in range(1, w+1):
        for b in range(w):
            if any(gcd(a*p+b, w) != 1 for p in labels):
                continue
            tested += 1
            check(all(a % q or b % q for q in qs))
            missed = [q for q in qs if a*b % q]
            for q in missed:
                check(-b*pow(a, -1, q) % q not in {p % q for p in labels})
            lost = [t for t in rough if gcd(a*t+b, w) != 1]
            check(lost == [t for t in rough if any((a*t+b) % q == 0 for q in missed)])
            touched += bool(missed)
            losses.add(len(lost))
    if cut:
        check(touched > 0 and max(losses) > 0)
    else:
        check(touched == 0 and losses == {0})
        check(tested == prod(2*(q-1) for q in qs))
    print("period", w, "delete", cut, "labels", len(labels),
          "maps", tested, "with exceptions", touched, "composites", len(rough),
          "lost counts", sorted(losses))


def weights():
    r = 15
    for q in primes(17):
        def mobius(d):
            factors = [p for p in primes(d) if d % p == 0]
            return (-1)**len(factors) if d == prod(factors) else 0

        def phi(d):
            return sum(gcd(a, d) == 1 for a in range(1, d+1))

        ds = list(range(1, r+1))
        g = sum(Fraction(mobius(i)**2, phi(i)) for i in ds if i % q)
        y = {i: Fraction(mobius(i) * int(bool(i % q)), phi(i))/g for i in ds}
        coeff = {i: i*sum(mobius(j//i)*y[j] for j in ds if j % i == 0) for i in ds}
        check(coeff[1] == 1 and all(abs(t) <= r for t in coeff.values()))
        check(sum(coeff[d]*coeff[e]/lcm(d, e) for d in ds for e in ds) == 1/g)
    print("Selberg identity", r, "excluded primes", primes(17))


def energy():
    count = 0
    for q in primes(43):
        for u in range(1, q):
            curve = [(v, u*pow(v, -1, q) % q) for v in range(1, q)]
            sums = Counter(((a+c) % q, (b+d) % q) for a, b in curve for c, d in curve)
            check(sum(t*t for t in sums.values()) <= 3*q*q)
            check(sums[(0, 0)] == q-1 and all(s <= 2 for (a, _), s in sums.items() if a))
            count += 1
    print("product curves", count)


def large():
    x, z = 100000, 100
    ps = primes(2*x)
    tape = [p for p in ps if p > x]
    qs = primes(z)
    w = prod(qs)
    a, b = 1, 2
    for q in qs[1:]:
        if a <= b:
            a *= q
        else:
            b *= q
    check(a*b == w and gcd(a, b) == 1 and a % 2 == 1)
    check(all(len({p % q for p in tape}) == q-1 for q in qs))
    all_rough = {r for r in range(tape[0], tape[-1]+1) if gcd(r, w) == 1}
    check(all_rough < {r for r in range(tape[0], tape[-1]+1) if gcd(a*r+b, w) == 1})
    semiprime = {r*s for r in ps if z < r <= isqrt(tape[-1]) for s in ps
                 if r <= s and tape[0] < r*s < tape[-1]}
    check(semiprime == all_rough-set(tape))
    check(all(t in all_rough for t in tape))
    cutoff, set_tape = prod(primes(isqrt(tape[-1]))), set(tape)
    check(all((gcd(t, cutoff) == 1) == (t in set_tape)
              for t in range(tape[0], tape[-1]+1)))
    print("large", tape[0], tape[-1], len(tape), "prime labels",
          len(semiprime), "extra semiprime images", "split", a, b)


def rigidity(ceiling):
    ps = primes(ceiling)
    g = [y-x for x, y in zip(ps, ps[1:])]
    d = [y-x for x, y in zip(g, g[1:])]

    def collision(width):
        seen = {}
        for i in range(len(ps)-width+1):
            v = d[i:i+width-2]
            common = gcd(*v) or 1
            key = tuple(z//common for z in v)
            for sign, label in ((1, key), (-1, tuple(-z for z in key[::-1]))):
                if label in seen:
                    j, rev = seen[label]
                    return (ps[j:j+width][::rev], ps[i:i+width][::sign])
                seen[label] = (i, sign)
        return None

    width = 3
    while True:
        example = collision(width)
        if example is None:
            break
        last = example
        width += 1
    def direct(row):
        return [a-2*b+c for a, b, c in zip(row, row[1:], row[2:])]
    left, right = map(direct, last)
    check(last[0] != last[1])
    check([x*(gcd(*right) or 1) for x in left] == [x*(gcd(*left) or 1) for x in right])
    print("ceiling", ceiling, "primes", len(ps), "first unique width", width)
    print("previous width", last, "signed row", left, right)


def decode(signed, ceiling, auxiliary):
    # The only input from the source is the scaled, signed second row.
    n = len(signed)+2
    l, r = n//4, 3*n//4
    divisor = gcd(*signed[l:r-1])
    check(divisor > 0)
    raw = [0]
    for value in signed:
        raw.append(raw[-1] + value)
    floor = min(raw[l:r])
    v = [a-floor for a in raw]
    check(all(t % divisor == 0 for t in v[l:r]))
    central = [x//divisor for x in v[l:r]]
    price = None
    for q in auxiliary:
        if q == 2:
            continue
        prev = None
        depth = 0
        for value in central:
            w = value % q
            depth = depth+1 if prev == w else 1
            prev = w
            if depth == q-1:
                price = q, q-w
                break
    check(price is not None)
    q0, least = price
    check(all(2*t % divisor == 0 for t in v))
    gaps = [2*t//divisor+2*least for t in v]
    check(min(gaps) > 0)
    offsets = [0]
    for x in gaps:
        offsets.append(offsets[-1]+int(x))
    hs = [x-offsets[l] for x in offsets]
    value, modulus = 0, 1
    for q in auxiliary:
        missing = set(range(q)) - {h % q for h in hs[l:r+1]}
        if len(missing) == 1:
            residue = -missing.pop()
            value += modulus*((residue-value)*pow(modulus, -1, q) % q)
            modulus *= q
    check(modulus > 2*ceiling)
    if value > ceiling:
        value -= modulus
    check(0 < abs(value) <= ceiling)
    return [(h+value)*(1 if value > 0 else -1) for h in hs], q0, least


def decode_controls():
    ps = primes(10**6)
    # 181 < log(10**6)**2. No candidate primality checks in decode.
    aux = primes(181)
    tested = 0
    records = Counter()
    for start in range(0, len(ps)-10000+1, 1000):
        for direction in (1, -1):
            run = ps[start:start+10000][::direction]
            gaps = [abs(b-a) for a, b in zip(run, run[1:])]
            row = [37*(b-a) for a, b in zip(gaps, gaps[1:])]
            recovered, q, least = decode(row, 10**6, aux)
            check(recovered == run)
            records[q, least] += 1
            tested += 1
    print("full signed decodes", tested, sorted(records.items()))


if __name__ == "__main__":
    affine(1000, 7, False)
    affine(1000, 7, True)
    weights()
    energy()
    large()
    rigidity(10**6)
    decode_controls()
