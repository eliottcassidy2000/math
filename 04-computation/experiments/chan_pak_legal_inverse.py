"""Recover legal singleton/four words. Certify the uniform address bound."""
from itertools import permutations, product
from chan_pak_adaptive_gap import C, ONE, concat

# -2, -1 = inactive and active singleton. Nonnegative letters are local masks.
PROFILES = {-2: ONE[0], -1: ONE[1], **dict(enumerate(C))}
TILES = {i: (p, f-g-q, g, f)
         for i, (g, f, p, q, *_) in PROFILES.items()
         if i < 0 or i.bit_count() <= 2}


def valuation(x):
    return (x & -x).bit_length()-1


def start():
    for i, (p, d, g, f) in TILES.items():
        if d:
            a = valuation(d)
            yield p, d >> a, g, f >> a, (i,)


def extensions(state):
    p, d, g, u, trace = state
    for i, (P, D, G, F) in TILES.items():
        if i == -1:
            if trace[-1] == -1:
                continue
            if (len(trace) > 1 and trace[-2] == -1 and trace[-1] >= 0
                    and trace[-1].bit_count() == 2):
                continue
        yield p*F+g*P, d*G+u*D, g*G, u*F, trace+(i,)


def compatible(a, b, c):
    p, d, g, u, _ = a
    q, e, h, v, _ = b
    w = 5**c
    return (w*p*v < (q+h)*u and q*u < w*(p+g)*v
            and (w*p*v-q*u) % min(w*g, h) == 0
            and (d*h-e*w*g) % min(u, v) == 0)


def certify():
    pairs = [(a, b, c) for a, b in product(start(), repeat=2)
             for c in range(3) if (c or a[-1] < b[-1]) and compatible(a, b, c)]
    totals = [len(pairs)]
    for _ in range(10):
        nxt = []
        for a, b, c in pairs:
            if a[3] <= b[3]:
                nxt.extend((s, b, c) for s in extensions(a) if compatible(s, b, c))
            else:
                nxt.extend((a, s, c) for s in extensions(b) if compatible(a, s, c))
        pairs = nxt
        totals.append(len(pairs))
    assert totals == [7, 1, 1, 2, 3, 6, 3, 6, 2, 4, 0]
    print('first-active pair counts', totals)


def possible(state, A, f, B, g, w, depth):
    # Prescribed normalized real and 5-adic reading A/f and 2-adic reading B/g.
    p, d, G, u, _ = state
    if not (w*p*f <= A*u < w*(p+G)*f
            and (A*u-w*p*f) % (w*G) == 0 and (B*w*G-d*g) % u == 0):
        return False
    return depth == 0 or any(possible(s, A, f, B, g, w, depth-1)
                             for s in extensions(state))


def decode(g, f, P, Q):
    """Unique canonical trace or None. Physical labels checked separately."""
    D = f-g-Q
    trace = []
    while True:
        if (f <= 0 or f & (f-1) or g <= 0 or
                not 0 <= P <= f-g or not 0 <= D <= f-g):
            return None
        n = f.bit_length()-1
        ks = []
        w = 1
        while w <= g:
            ks.append(w)
            w *= 5
        if ks[-1] != g or 5*(len(ks)-1) > n:
            return None
        if D == 0:
            if P:
                return None
            trace.extend([-2]*(n-5*(len(ks)-1))+[0]*(len(ks)-1))
            break
        v = valuation(D)
        choices = []
        for s in start():
            i = s[-1][0]
            p, d, G, F = TILES[i]
            t = v-valuation(d)
            for k, w in enumerate(ks):
                if t >= 5*k and w*G <= g and F << t <= f:
                    if possible(s, P << v, f, D >> v, g, w, 10):
                        choices.append((k, t, w, i))
        assert len(choices) <= 1
        if not choices:
            return None
        k, t, w, i = choices[0]
        trace.extend([-2]*(t-5*k)+[0]*k+[i])
        p, d, G, F = TILES[i]
        g //= w*G
        f //= F << t
        P, a = divmod(P-f*w*p, w*G)
        D, b = divmod(D-(g*d << t), F << t)
        if a or b:
            return None
    return tuple(trace)


def digital(trace, arbitrary=False):
    """All possible (weight, position XOR) under given or arbitrary local labels."""
    states = {(0, 0, 0)}
    offset = 0
    for i in trace:
        if i < 0:
            bits = [(i+2,)]
        else:
            pattern = tuple(i >> j & 1 for j in range(4))
            bits = set(permutations(pattern)) if arbitrary else [pattern]
        length = 1 if i < 0 else 4
        nxt = set()
        for pattern in bits:
            if any(a*b for a, b in zip(pattern, pattern[1:])):
                continue
            inc = 0
            for j, b in enumerate(pattern, offset+1):
                if b:
                    inc ^= j
            for last, wt, nim in states:
                if not last*pattern[0]:
                    nxt.add((pattern[-1], wt+sum(pattern), nim ^ inc))
        states = nxt
        offset += length
    return {(w, n) for _, w, n in states}


def tests():
    count = 0
    for n in (1, 2, 3):
        for word in product(TILES, repeat=n):
            if not digital(word, arbitrary=True):
                continue
            prof = concat(PROFILES[i] for i in word)
            trace = decode(*prof[:4])
            assert trace and concat(PROFILES[i] for i in trace) == prof
            assert digital(trace, True) == digital(word, True)
            assert digital(trace) == digital(word)
            count += 1
    print('legal traces with arbitrary labels through three tiles', count)


def legal_bits(n):
    return [y for y in range(1 << n) if not y & (y << 1)]


def block_maps(n, i, last):
    # One four after i singletons and before n-i. Bit d flags P=d.
    out = []
    for perm in permutations(range(4)):
        rows = [0, 0]
        for m in range(16):
            z = sum(((m >> j) & 1) << p for j, p in enumerate(perm))
            if z & (z << 1):
                continue
            for x in legal_bits(i):
                for y in legal_bits(n-i):
                    full = (((((last << i) + x) << 4)
                             + int(f'{z:04b}'[::-1], 2)) << (n-i))+y
                    if full & (full << 1):
                        continue
                    digit = ((32*x+C[m][2]) << (n-i))+5*y
                    rows[full & 1] |= 1 << digit
        out.append(tuple(rows))
    return out


def scores(groups):
    # Zero endings dominate one endings. The two cost vectors correspond
    # to appending a four or a singleton to the merged family.
    best_f = best_s = 0

    def visit(j, a, b):
        nonlocal best_f, best_s
        if j < len(groups)-1:
            for x, y in groups[j]:
                visit(j+1, a | x, b | y)
            return
        for x, y in groups[j]:
            left, right = a | x, b | y
            z, o = left.bit_count(), (right & ~left).bit_count()
            r = 6839*z+4226*o
            t = 1613*z+1000*o
            if r > best_f:
                best_f = r
            if t > best_s:
                best_s = t

    visit(0, 0, 0)
    return best_f, best_s


def sparsity():
    total = 0
    for last, target, all_zero in [(0, 1000, 11065), (1, 613, 6839)]:
        bound = all_zero << 9
        table = []
        for n in range(5):
            left, right = scores([block_maps(n, i, last) for i in range(n+1)])
            total += 24**(n+1)
            table.append(left)
            bound += left << (4-n)
        bound += right << 4
        assert 1000*bound < 991*(target << 14)
        print('prior, four scores, singleton score, numerator, denominator',
              last, table, right, bound, target << 14)
    assert 991**1100 * 2**14 < 1000**1100
    print('local label schedules', total)


if __name__ == '__main__':
    certify()
    tests()
    sparsity()
