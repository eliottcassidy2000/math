"""Exact tests for the five choices, Nim filters and independent E switches."""
from collections import defaultdict
from functools import reduce
from itertools import product
from math import gcd
from operator import xor
from random import Random

from chan_pak_adaptive_gap import C, FOUR, ONE, chain, concat, letter, profile

F = 1024
CHOICES = [(0, 25), (1, 30), (2, 58), (3, 30), (5, 214)]
ALPHA = [letter(9, i, mask) for i, mask in CHOICES]
MASKS = [mask for i, mask in CHOICES]


def height(prof):
    g, f, p, q, s, t, e = prof
    return g+p-s-e


def alphabet():
    assert ALPHA == [(5, F, 432, *row) for row in [
        (971, 0, 3, 18), (965, 0, 5, 22), (929, 0, 5, 36),
        (893, 0, 5, 52), (557, 2, 5, 190)]]
    assert [mask.bit_count() for mask in MASKS] == [3, 4, 4, 4, 5]
    for n in range(4, 10):
        residues = defaultdict(set)
        for i in range(n-3):
            for mask in range(1 << n):
                g, f, p, q, *_ = letter(n, i, mask)
                residues[p].add(q % 5)
        full = sorted(p for p, v in residues.items() if len(v) == 5)
        assert full == ([] if n < 9 else [300, 432, 462, 557, 587, 719])
    print("First full digits", full)


def formula(left, word, b):
    G, _, t, _, s, _, _ = left
    assert s == 0 and G % 25 == 0 and t % 5
    m = len(word)
    d = [t]
    for i in range(m):
        d.append(F*d[-1]+432*5**i*G)
    x = d[-1] << b
    a = [ALPHA[w] for w in word]
    h = x+5**m*(height(left)-t)
    h += sum(5**(m-1-i)*(v[3]-F+5)*d[i] for i, v in enumerate(a))
    h -= 5**(m-1)*G*(sum(v[6]+v[4] for v in a)-a[-1][4])
    if m > 1:
        h += 5**(m-2)*G*sum(l[4]*r[5] for l, r in zip(a, a[1:]))
    actual = concat([left, *a, chain(0, b)])
    assert actual[0] == G*5**m and actual[2] == x and actual[4] == 0
    assert height(actual) == h
    H = x-5**m*t-90*sum(5**(m-1-i)*d[i] for i in range(m))-36*m*5**(m-1)*G
    if all(w == 2 for w in word):
        assert h == H+5**m*height(left)
    return h, H, x, d


def recursion():
    # u/G0 = 2 mod 16, G0=25. Real target t-50u for the inner inverse.
    v = 10**12 + 9
    core = concat([chain(v, v.bit_length()), C[8], C[12], chain(2, 4)])
    G0, _, u, *_ = core
    assert (u-2*G0) % 16 == 0
    lefts = [concat([core, letter(6, i, 15), chain(0, 3)]) for i in (0, 2)]
    t = 8*(128*u+108*G0)
    assert all(left[2] == t for left in lefts)
    tests = 0
    for m in range(1, 7):
        previous = None
        for left in lefts:
            residues = set()
            order = []
            for rev in product(range(5), repeat=m):
                word = rev[::-1]
                h, H, x, digits = formula(left, word, 3)
                residues.add(h % 5**m)
                order.append(h)
                assert 45*2*digits[-2] < x-H-5**m*(t-50*u) < 52*2*digits[-2]
                if rev[0] in (1, 2, 3):
                    assert (h-2*x) % 5
                j = next((j for j, w in enumerate(rev) if w != 2), m)
                delta = h-H-5**m*(t-50*u)
                assert abs(delta) > 5**m*u and delta % 5**j == 0
                if j < m:
                    assert delta % 5**(j+1)
                    assert (delta > 0) == (rev[j] < 2)
                    if rev[j] in (1, 3):
                        unit = 5**j*digits[m-j-1]
                        assert 30*unit < abs(delta) < 42*unit
                else:
                    assert (delta > 0) == (left == lefts[0])
                tests += 1
            assert len(residues) == 5**m
            assert all(a > b for a, b in zip(order, order[1:]))
            if previous is not None:
                assert all(a > b for a, b in zip(order, previous[1:]))
                assert all(a % 5**m == b % 5**m for a, b in zip(order, previous))
            previous = order
    print("Full suffix tests", tests)
    return lefts


def nim(word, offset):
    ones = [offset+9*i+j+1 for i, w in enumerate(word)
            for j in range(9) if MASKS[w] >> j & 1]
    return len(ones), reduce(xor, ones, 0)


def chunk(L, offset, rng):
    # Cover one 2L-letter chunk. Match two independently sampled halves.
    pieces = defaultdict(list)
    for i in range(L):
        a = offset+9*i+1
        if a//L == (a+8)//L:
            pieces[a//L].append(i)

    def half():
        word = [2]*L
        for sites in pieces.values():
            k = rng.randrange(len(sites)//2+1)
            vals = [0, 4]*k+[rng.choice([1, 2, 3]) for _ in range(len(sites)-2*k)]
            rng.shuffle(vals)
            for i, val in zip(sites, vals):
                word[i] = val
        return word

    target = nim([2]*L, offset)
    seen = {}
    while True:
        w = half()
        n, x = nim(w, offset)
        assert n == target[0] and x//L == target[1]//L
        if x % L in seen:
            both = seen[x % L]+w
            assert nim(both, offset) == nim([2]*(2*L), offset)
            return both
        seen[x % L] = w


def signed(left):
    rng = Random(51050)
    m = 200
    middle = [2]*m
    target = formula(left, middle, 1)[0]
    tests = 0
    for offset in (0, 5, 67, 1907):
        for e in range(9):
            chunk(2**e, offset, rng)
        seen = {}
        extra = [i for i in range(48) if (offset+9*i+3) % 8 == 0]
        assert len(extra) == 6
        for pivot in range(48, m):
            a = offset+9*pivot+3
            change = a ^ (a+3)
            if change not in seen:
                seen[change] = pivot
                continue
            mate = seen[change]
            w = middle.copy()
            for start, stop in [(48, mate), (mate+1, pivot)]:
                while stop-start >= 2:
                    L = 1 << ((stop-start).bit_length()-2)
                    w[start:start+2*L] = chunk(L, offset+9*start, rng)
                    start += 2*L
            w[mate] = 1
            for sign in (1, 3):
                w[pivot] = sign
                mods = set()
                for r in (0, 2, 4):
                    v = w.copy()
                    for site in extra[:r]:
                        v[site] = 1
                    assert nim(v, offset) == nim(middle, offset)
                    h = formula(left, v, 1)[0]
                    mods.add((h-target) % 3)
                    assert (h > target) == (sign == 1)
                    tests += 1
                assert mods == {0, 1, 2}
    print("Signed absolute-position tests", tests)


def progression():
    def marked_core(start, mask, perm):
        rows = [sum(1 << perm[j] for j in range(4) if FOUR[i] >> j & 1)
                for i in sorted(range(4), key=perm.__getitem__)]
        local = sum(1 << perm[i] for i in range(4) if mask >> (start+i) & 1)
        changed = (mask & ~(15 << start)) | (local << start)
        core = concat([ONE[mask >> j & 1] for j in range(start)]
                      + [profile(rows, local)]
                      + [ONE[mask >> j & 1] for j in range(start+4, 8)])
        assert core == letter(8, start, mask)
        return concat([ONE[0], core, chain(0, 7)]), changed

    tests = 0
    for parity, perm in enumerate(((0, 1, 3, 2), (2, 3, 1, 0))):
        blocks, masks = zip(*(marked_core(i, mask, perm)
                              for i, mask in [(0, 180), (3, 198)]))
        assert blocks == tuple((5, 131072, 26752, 130351, 0, 5, e) for e in (140, 142))
        for d in range(parity, 2048, 2):
            assert all(mask.bit_count() == 4 for mask in masks)
            assert len({reduce(xor, (d+j+1 for j in range(8) if mask >> j & 1))
                        for mask in masks}) == 1
        for r in range(1, 10):
            for l, tail in [(chain(3, 2), chain(0, 1)),
                            (C[13], concat([chain(2, 4), ALPHA[4], ALPHA[0], ONE[0]]))]:
                initial = concat([l]+[blocks[1]]*r+[tail])
                step = 2*(initial[0]//5)
                realized = set()
                for w in product(range(2), repeat=r):
                    a = concat([l]+[blocks[j] for j in w]+[tail])
                    assert a[:-1] == initial[:-1]
                    assert height(a)-height(initial) == step*w.count(0)
                    realized.add(height(a))
                    tests += 1
                assert len(realized) == r+1
    print("Independent switch tests", tests)


def geometry():
    pairs = []
    for r, mask in ((7, 913), (4, 1201)):
        a = concat([letter(r, 0, mask & ((1 << r)-1)), letter(11-r, 0, mask >> r)])
        pairs.append(a)
        for d in range(2):
            perm = [(0, 1, 3, 2), (2, 3, 1, 0)][d]
            sites = sorted(1+(perm[t] if t < 4 else
                              r+perm[t-r] if r <= t < r+4 else t)
                           for t in range(11) if mask >> t & 1)
            expected = ([[1, 5, 8, 9, 11], [3, 5, 9, 10, 11]] if r == 7
                        else [[1, 5, 6, 7, 11], [3, 5, 7, 8, 11]])
            assert sites == expected[d]
    assert pairs == [(25, 8192, 2025, 3364, 15, 20, 1160),
                     (25, 8192, 2025, 3364, 25, 20, 1158)]
    blocks = [concat([ONE[0], a, chain(0, 4)]) for a in pairs]
    assert blocks == [(25, 262144, 32400, 252513, 0, 25, e) for e in (1160, 1158)]
    for r in range(1, 9):
        words = [concat([ONE[1]]+[blocks[i] for i in w]) for w in product(range(2), repeat=r)]
        assert len({a[:-1] for a in words}) == 1
        assert {height(a)-height(words[0]) for a in words} == {
            i*2*5**(2*r-2) for i in range(r+1)}
    # All words of up to three tiles. Check the actual fifth digit at boundaries.
    tests = 0
    for n in range(1, 4):
        for w in product(list(ONE)+C, repeat=n):
            a = concat(w)
            g, f, x, q = a[:4]
            det = f*height(a)-x*q
            B = max([i[0] for i in w]+[i[0]*j[0] for i, j in zip(w, w[1:])])
            assert det % (g//B) == 0
            if g >= 25:
                c = sum(i[4]*j[5] for i, j in zip(w, w[1:]) if i[0]*j[0] == 25)
                assert (det//(g//25)-f*c) % 5 == 0
            tests += 1
    print("Determinants", tests)
    return blocks


def inverse_candidates(x, target, terminal):
    """Necessary (K,f,S,Q,h) for an active first tile. No word is asserted."""
    if x <= 0:
        raise ValueError("The gap multiplier must be positive")
    alpha, beta, gamma = terminal
    A, C0 = alpha+beta, -2*alpha+beta+2*gamma
    for width in range(x.bit_length(), x.bit_length()+3):
        f = 1 << width
        if 5*f > 32*x:
            break
        for k in range(width//5+1):
            g, tiles = 5**k, width-4*k
            if x > f-g:
                continue
            ends = set()
            if width > 5*k:
                ends.add(g*(x % 2))
            if k:
                ends.update(g//5*w[4] for w in C if (x-g//5*w[2]) % 32 == 0)
            modulus = 5**max(0, k-2)
            divisor = gcd(x, modulus)
            step = modulus//divisor
            for S in sorted(ends):
                h, rem = divmod(target-beta*(g+S)-C0*x, A)
                if rem or h < 1 or h > g+x-S or h % 2 == 0 or h*f % divisor:
                    continue
                # 2-n <= (h-PQ/f)/g <= 71n/40, n = tiles.
                lo = max(0, -((71*tiles*g-40*h)*f//(40*x)))
                hi = min(f-g, (h+(tiles-2)*g)*f//x)
                res = h*f//divisor * pow(x//divisor, -1, step) % step
                for q in range(lo+(res-lo) % step, hi+1, step):
                    yield k, f, S, q, h


def inverse_tests():
    for a in list(ONE)+C:
        g, f, p, q = a[:4]
        det = height(a)*f-p*q
        assert g*f <= det and 40*det <= 71*g*f
    terminal = (809, 17560, 177435)
    alpha, beta, gamma = terminal
    tests = 0
    for n in range(1, 4):
        for w in product(list(ONE)+C, repeat=n):
            if not w[0][2]:
                continue
            a = concat(w)
            g, f, x, q, s = a[:5]
            k = sum(tile[0] == 5 for tile in w)
            h = height(a)
            target = (alpha+beta)*h+beta*(g+s)+(-2*alpha+beta+2*gamma)*x
            assert (k, f, s, q, h) in inverse_candidates(x, target, terminal)
            tests += 1
    print("Inverse list inclusion tests", tests)


def legal():
    core = [profile([6, 12, 24, 17, 3], m) for m in (9, 6)]
    assert core == [(15, 120, 42, 63, 6, 9, e) for e in (8, 10)]
    blocks = [concat([chain(0, 2), c, ONE[0]]) for c in core]
    for r in range(1, 9):
        results = set()
        for w in product(range(2), repeat=r):
            a = concat([ONE[1]]+[blocks[j] for j in w])
            sites = [1]+[3+8*i+k for i, j in enumerate(w) for k in ((1, 3), (2, 4))[j]]
            assert all(y-x > 1 for x, y in zip(sites, sites[1:]))
            results.add((a[:-1], reduce(xor, sites), height(a)+2*15**(r-1)*sum(w)))
        assert len(results) == 1
    print("Legal blocks through eight copies")


def decoder(double):
    # Sample reverse runs, forcing some successes amid random chain fallbacks.
    single = [concat([ONE[0], letter(8, i, m), chain(0, 7)]) for i, m in [(0, 180), (3, 198)]]
    rng = Random(20261207)
    for k in range(1, 13):
        for mixed in (False, True):
            quota = [1]*k if not mixed else [2]*(k//2)+[1]*(k % 2)
            for _ in range(10):
                tail = [(rng.choice(ONE),)]
                for a in quota:
                    block = single if a == 1 else double
                    w = 16+a
                    for _ in range(rng.randrange(4)):
                        digit = rng.randrange(1 << w)
                        tail.append((chain(digit, w),))
                    tail.append(tuple(block))
                lead = rng.randrange(1 << 24, 1 << 25)
                x = concat([chain(lead, 25)]+[s[0] for s in tail[::-1]])[2]
                j = k
                y = (x-5**k*(x % 2))//2
                read = [(ONE[x % 2],)]
                for a in quota:
                    block = single if a == 1 else double
                    w = 16+a
                    f = 1 << w
                    test = 5**(j-a)*block[0][2]
                    while (y-test) % f:
                        digit = y*pow(5**j, -1, f) % f
                        read.append((chain(digit, w),))
                        y = (y-5**j*digit)//f
                        assert len(read) <= len(tail)
                    read.append(tuple(block))
                    y = (y-test)//f
                    j -= a
                assert j == 0
                first = chain(y, y.bit_length())
                u = concat([first]+[s[0] for s in read[::-1]])
                v = concat([first]+[s[-1] if len(s) == 2 and (s[0][0] == 25 or not mixed)
                                    else s[0] for s in read[::-1]])
                assert u[:-1] == v[:-1] and u[2] == x
                assert abs(height(v)-height(u)) == (
                    (k//2)*2*(5**k//25) if mixed else k*2*5**(k-1))
    print("Reverse decoder tests", 240)


if __name__ == "__main__":
    alphabet()
    prefixes = recursion()
    signed(prefixes[0])
    progression()
    decoder(geometry())
    legal()
    inverse_tests()
