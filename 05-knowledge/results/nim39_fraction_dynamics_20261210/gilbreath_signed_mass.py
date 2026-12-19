"""Local identities for the signed-mass bounds. Python 3.10+."""
from itertools import combinations, product


def lucas(m, x):
    return int((x & m) == m)


def boxes():
    tests = wraps = 0
    for B in (4, 8, 16, 32):
        for D in (1, 2, 4):
            if 2*D > B:
                continue
            for Q in (2, 4, 8, 16, 32):
                if Q > B:
                    continue
                for r in range(B):
                    q = (r+D-1)//(2*D)
                    m = 2*D*(q & (q-1)) % Q
                    for a, b in product(range(D), repeat=2):
                        j = (r+a) % B
                        # x is c-i, reduced modulo Q. Test only low bits.
                        assert all(lucas(j % Q, x+b) <= lucas(m, x)
                                   for x in range(Q))
                        tests += 1
                        wraps += (r+a >= B)
    return tests, wraps


def osc(word):
    lo = hi = s = 0
    for y in word:
        s += y
        lo = min(lo, s)
        hi = max(hi, s)
    return hi-lo


def four(d, Q, origins, masks):
    """Build an arbitrary low table coupled to four signed translated tests."""
    cuts = sorted({0, d, *(x % d + 1 for x in origins)})
    pieces = list(zip(cuts, cuts[1:]))
    words, by_block = {}, {}
    for start in range(d, Q, d):
        for i, (left, right) in enumerate(pieces):
            for r in range(left, right):
                high = tuple(lucas(m//d, (x-start-r)//d)
                             for x, m in zip(origins, masks))
                key = (start, i)
                assert by_block.setdefault(key, high) == high
                low = sum(lucas(m % d, x-r)*h*(1 << j)
                          for j, (x, m, h) in enumerate(zip(origins, masks, high)))
                bit = ((low + 1)*(r + 3) ^ (low >> 2)).bit_count() & 1
                assert words.setdefault((i, high, r), 1-2*bit) == 1-2*bit
    assert len(set((i, h) for (_, i), h in by_block.items())) <= 80
    checks = total = 0
    for skip in range(4):
        for i, (left, right) in enumerate(pieces):
            m = (masks[skip] % Q)//d
            cap = (Q//d) >> m.bit_count()
            keys = {h for (_, j), h in by_block.items() if j == i}
            def part(h):
                return tuple(words[i, h, r] for r in range(left, right))
            E = max(osc(part(h)) for h in keys)
            used = 0
            for (start, j), h in by_block.items():
                if j != i:
                    continue
                k = h[:skip] + (0,) + h[skip+1:]
                if k not in keys:
                    k = h
                used += h[skip]
                assert osc(a-b for a, b in zip(part(h), part(k))) <= 2*E*h[skip]
                total += 1
            assert used <= cap
            checks += 1
    return checks, total


if __name__ == '__main__':
    print('boxes and wraps', boxes())
    checks = total = 0
    for origins in combinations(range(9), 4):
        for d in (2, 4, 8):
            for masks in ((1, 6, 12, 8), (39, 58, 76, 105), (96, 112, 116, 117)):
                c, t = four(d, 64, origins, masks)
                checks += c
                total += t
    print('arcs and block comparisons', checks, total)
