"""Complete fixed-gap inverse with counts and witness words, using integer arithmetic."""
from collections import defaultdict
from itertools import product
from math import gcd, lcm

from chan_pak_adaptive_gap import C, ONE, concat
from chan_pak_primitive_port_growth import join
from chan_pak_recursive_interval import inverse_candidates

# Named letters specify profile, number of physical sites, and physical bit mask.
# (-2,-1) denote the two singleton letters. 0,...,15 are the ordinary four.
FOURS = {**{i-2: (p, 1, i) for i, p in enumerate(ONE)},
         **{i: (p, 4, i) for i, p in enumerate(C)}}


def digital(pos, last, weight, nim, width, mask, legal, track):
    if legal and (mask & (mask << 1) or last & mask):
        return None
    if not track:
        return 0, mask >> (width-1) if legal else 0, 0, 0
    for j in range(width):
        if mask >> j & 1:
            nim ^= pos+j+1
    return pos+width, mask >> (width-1) if legal else 0, weight+mask.bit_count(), nim


def merge(table, key, count, witness):
    if key in table:
        count0, witness0 = table[key]
        table[key] = (count0+count, witness0)
    else:
        table[key] = (count, witness)


def lcm_budget(menu):
    return lcm(*(a[0] for a, _, _ in menu.values()))**2


def possible_tail(pr, g, f, x, q, apex, budget):
    """Test the two cut equations and the suffix determinant."""
    ga, fa, pa, qa = pr[:4]
    gb, rem = divmod(g, ga)
    if rem:
        return False
    fb, rem = divmod(f, fa)
    if rem or gb > fb:
        return False
    pb, rem = divmod(x-fb*pa, ga)
    if rem or not 0 <= pb <= fb-gb:
        return False
    qb, rem = divmod(q-gb*qa, fa)
    if rem or not 0 <= qb <= fb-gb:
        return False
    return apex is None or (fb*apex-x*qb) % (gb//gcd(budget, gb)) == 0


def complete(g, f, x, q, *, apex=None, menu=FOURS, legal=False, track=False):
    """Map (S,T,E,h,weight,Nim) to (number of named words, one witness).

    The first tile must be active. Pass track=True to retain weight and XOR,
    otherwise both output fields are zero. The final site ell is external.
    For general menus, specify apex for the mixed-product complexity bound.
    """
    if not (0 < g < f and 0 < x <= f-g and 0 <= q <= f-g):
        return {}
    budget = lcm_budget(menu)
    layer = {(None, 0, 0, 0, 0): (1, ())}
    out = {}
    while layer:
        nxt = {}
        for (pr, pos, last, weight, nim), (cnt, word) in layer.items():
            if pr and pr[:2] == (g, f):
                s, t, e = pr[4:]
                h = g+x-s-e
                if apex is None or h == apex:
                    merge(out, (s, t, e, h, weight, nim), cnt, word)
                continue
            for label, (tile, width, mask) in menu.items():
                if pr is None and not tile[2]:
                    continue
                a = join(pr, tile) if pr is not None else tile
                if not possible_tail(a, g, f, x, q, apex, budget):
                    continue
                data = digital(pos, last, weight, nim, width, mask, legal, track)
                if data is not None:
                    merge(nxt, (a, *data), cnt, word+(label,))
        layer = nxt
    return out


def candidates_mixed(x, target, terminal, menu):
    """Yield necessary (g,f,S,Q,h) in any fixed finite menu."""
    types = {a[:2] for a, _, _ in menu.values()}
    if not all(0 < g < f for g, f in types) or x <= 0:
        raise ValueError("Use nonempty tournament tiles and positive x")
    alpha, beta, gamma = terminal
    A, C0 = alpha+beta, -2*alpha+beta+2*gamma
    bound = max((x*a[1]//a[2] for a, _, _ in menu.values() if a[2]), default=0)
    # Tile h/g <= 1+f/g, PQ/(fg) <= f/g. Joins cost at most two.
    error = (3+max(f//g+1 for g, f in types))*bound.bit_length()
    budget = lcm_budget(menu)
    seen = {(1, 1)}
    stack = [(1, 1)]
    while stack:
        g, f = stack.pop()
        for gi, fi in types:
            pair = g*gi, f*fi
            if pair[1] <= bound and pair not in seen:
                seen.add(pair)
                stack.append(pair)
        if x > f-g:
            continue
        mod = g//gcd(g, budget)
        divisor = gcd(x, mod)
        step = mod//divisor
        ends = {(g//a[0])*a[4] for a, _, _ in menu.values()
                if g % a[0] == f % a[1] == 0 and (x-(g//a[0])*a[2]) % a[1] == 0}
        for s in ends:
            h, rem = divmod(target-beta*(g+s)-C0*x, A)
            if rem or not 1 <= h <= g+x-s or not h % 2 or h*f % divisor:
                continue
            lo = max(0, -((error*g-h)*f//x))
            hi = min(f-g, (h+error*g)*f//x)
            res = h*f//divisor * pow(x//divisor, -1, step) % step
            for q in range(lo+(res-lo) % step, hi+1, step):
                yield g, f, s, q, h


def solve(x, target, terminal, *, menu=FOURS, legal=False, marks=None):
    """Yield exact (profile, multiplicity, witness) at x, target and slot triple.

    marks=(weight, XOR) refers to the first apex. The second wins only at ell.
    Named words are counted, not isomorphism classes.
    """
    if x <= 0:
        raise ValueError("Use positive x")
    if menu is FOURS:
        candidates = ((5**k, f, s, q, h)
                      for k, f, s, q, h in inverse_candidates(x, target, terminal))
    else:
        candidates = candidates_mixed(x, target, terminal, menu)
    for g, f, s, q, h in candidates:
        choices = complete(g, f, x, q, menu=menu, apex=h, legal=legal,
                           track=marks is not None)
        for (end, t, e, _, w, nim), (count, sample) in choices.items():
            if end == s and (marks is None or marks == (w, nim)):
                yield (g, f, x, q, s, t, e), count, sample


# Each entry gives two eleven-site cores. Bits in starts mark the first
# site of a four. A common 10 and four trailing zeros bring the length to 17.
CORES = [((913, 129), (1201, 17)), ((587, 129), (569, 136)),
         ((715, 129), (697, 136)), ((1739, 129), (1721, 136))]


def code(mask, starts):
    word = [-1, -2]
    j = 0
    while j < 11:
        if starts >> j & 1:
            word.append(mask >> j & 15)
            j += 4
        else:
            word.append((mask >> j & 1)-2)
            j += 1
    assert j == 11
    return tuple(word+[-2]*4)


def read(word, menu=FOURS):
    return concat(menu[i][0] for i in word)


def positions(word, offset):
    permutation = (2, 3, 1, 0) if offset % 2 else (0, 1, 3, 2)
    sites = set()
    for j in word:
        _, n, mask = FOURS[j]
        for t in range(n):
            if mask >> t & 1:
                sites.add(offset+1+(permutation[t] if n == 4 else 0))
        offset += n
    return sites


def prefix_test(first, second):
    G, F, X, Q = read(first+second)[:4]

    def walk(w, a):
        g, f, p, q = a[:4] if a else (1, 1, 0, 0)
        if p*F >= (X+G)*f or (p+g)*F <= X*f:
            return
        if (p*F-X*f) % min(g, G) or (q*G-Q*g) % min(f, F):
            return
        if f >= 2**19 or g > 25:
            yield w
            return
        for i, (tile, _, _) in FOURS.items():
            yield from walk(w+(i,), join(a, tile) if w else tile)

    return set(walk((), None))


def codes_test():
    blocks = [tuple(code(*core) for core in pair) for pair in CORES]
    profiles = [(294544, 505026, 10766), (339152, 515114, 5876),
                (339552, 507946, 10518), (340032, 498730, 16522)]
    for i, (a, b) in enumerate(blocks, 1):
        x, q, e = profiles[i-1]
        assert read(a) == (25, 2**19, x, q, 0, 0, e)
        assert read(b) == (25, 2**19, x, q, 0, 0, e-2*i)
        for off in range(2):
            u, v = positions(a, off), positions(b, off)
            changed = sorted(u ^ v)
            assert len(u) == len(v) and len(changed) == 4 and changed[0] % 2 == 0
            assert changed == list(range(changed[0], changed[0]+4))
        samples = complete(25, 2**19, x, q)
        assert all(n == 1 for n, _ in samples.values())
        assert {w for n, w in samples.values()} == {a, b}
        for c, _ in blocks:
            assert prefix_test(a, c) == {a, b}
    print("Four classes and all sixteen two-block tests passed")
    first = blocks[0][0]
    from math import comb
    r = 40
    shape = read(first*r)
    result = complete(*shape[:4])
    assert len(result) == r+1
    for j, (state, (count, sample)) in enumerate(sorted(result.items(), key=lambda p: p[0][3])):
        assert count == comb(r, j) and read(sample)[-1] == state[2]
        assert state[2] == shape[-1]-2*25**(r-1)*j
    print("Blocks, words, heights", r, sum(n for n, _ in result.values()), len(result))


def test_short(menu, limit):
    from collections import Counter
    grouped = defaultdict(Counter)
    bare = Counter()
    for n in range(1, limit+1):
        for w in product(menu, repeat=n):
            if not menu[w[0]][0][2]:
                continue
            a = read(w, menu)
            s, t, e = a[4:]
            h = a[0]+a[2]-s-e
            bits = [int(mask >> j & 1) for _, width, mask in (menu[i] for i in w)
                    for j in range(width)]
            nim = 0
            for i, b in enumerate(bits, 1):
                if b:
                    nim ^= i
            legal = not any(i*j for i, j in zip(bits, bits[1:]))
            grouped[a[:4]][s, t, e, h, sum(bits), nim, legal] += 1
            bare[a] += 1
    for data, counts in grouped.items():
        for legal in (False, True):
            computed = complete(*data, menu=menu, legal=legal, track=True)
            expected = Counter()
            for key, n in counts.items():
                if not legal or key[-1]:
                    expected[key[:-1]] += n
            assert expected == {k: a for k, (a, _) in computed.items()}
            for k, (_, w) in computed.items():
                assert read(w, menu) == data+k[:3]
    # Check target-aware cut pruning throughout. Run the outer list on
    # small examples where the mixed-menu list constant stays modest.
    for a, count in bare.items():
        g, _, x, _, s, _, e = a
        h = g+x-s-e
        precise = complete(*a[:4], menu=menu, apex=h)
        assert precise[s, a[5], e, h, 0, 0][0] == count
        if x > (128 if menu is FOURS else 12):
            continue
        target = 18369*h+17560*(g+s)+(-2*809+17560+2*177435)*x
        ans = {p: n for p, n, w in solve(x, target, (809, 17560, 177435), menu=menu)}
        assert ans[a] == count
    print("Named letters, short words, distinct profiles", len(menu), sum(bare.values()), len(bare))


def main():
    from chan_pak_adaptive_gap import profile
    test_short(FOURS, 3)
    mixed = {i: FOURS[i] for i in (-2, -1, 1, 7)}
    # 5 | 100, and the triangle has 3 | gcd(g,f).
    for a in ((16, 17, 3, 7, 12), (2, 4, 1)):
        for mask in (1, 3):
            mixed[len(a), mask] = profile(a, mask), len(a), mask
    test_short(mixed, 3)
    codes_test()


if __name__ == "__main__":
    main()
