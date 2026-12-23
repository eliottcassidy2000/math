"""All widths for a prescribed positive two-apex gap, with direct transfer tests."""
from collections import Counter
from itertools import product
from chan_pak_two_apex_23_61 import transfer


def f(bits):
    return sum(b * 2**j * 3**(len(bits)-1-j) for j, b in enumerate(bits))


def value(word):
    u = v = x = 0
    for d in word:
        a, b = divmod(d, 2)
        x, u, v = 3*x+u*b+v*a, 2*u+a, 2*v+b
    return x


def all_words(cap):
    """All strong marked words at 1 <= c_3/2 <= cap, as tuples of digits."""
    r = 1
    while 3**(r-1) <= cap:
        for w in product(range(4), repeat=r):
            if w[0] < 2:
                continue
            y, b = value(w), f([d//2 for d in w])
            for v in range(1, (cap-y)//b+1):
                word = tuple(map(int, bin(v)[2:])) + w
                x = v*b+y
                assert x == value(word)
                yield x, word
                yield x, tuple(2*(d%2)+d//2 for d in word)
            # When both first bits win, cut immediately before the
            # next nonzero letter, giving two equal power-of-two prefixes.
            b += f([d % 2 for d in w])
            j = 0
            while (1 << j)*b+y <= cap:
                x = (1 << j)*b+y
                word = (3,) + (0,)*j + w
                assert x == value(word)
                yield x, word
                if w[0] == 2:
                    yield x, tuple(2*(d%2)+d//2 for d in word)
                j += 1
        r += 1


def census(cap):
    counts = Counter()
    triples = {}
    for x, w in all_words(cap):
        counts[x] += 1
        if x <= 243:
            _, a, b, c = transfer(w)
            assert c == 2*x
            p = 809*a + 17560*b + 177435*c
            assert p + 480*x == 809*a + 17560*b + 177675*c
            triples.setdefault(x, set()).add(p)
    assert len(counts) == cap
    print("all-width counts", cap, sum(counts.values()), max(counts.values()),
          [x for x in counts if counts[x] == max(counts.values())][:8])
    print("up to 243", sum(counts[x] for x in triples),
          sum(map(len, triples.values())), min(map(len, triples.values())),
          max(map(len, triples.values())))
    print("gap one base counts", sorted(triples[1]))


def solve_linear(v, target, t):
    """All u with value(2*u+v)+t*f(u)=target, v[0]=1."""
    from bisect import bisect_left, bisect_right
    n = len(v)
    k = (2*n+1)//3
    a = [value(tuple(b + 2*(j == i) for j, b in enumerate(v))) +
         t*2**i*3**(n-1-i) for i in range(n)]
    selected = list(range(8, k-10, 2))
    fixed = [i for i in range(k) if i not in selected]
    for j, i in enumerate(selected):
        assert a[i] > sum(a[r] for r in selected[j+1:])+sum(a[k:])
    for i in range(n):
        assert a[i] >= 0
    table = sorted((sum(b*c for b, c in zip(a[k:], suffix)), suffix)
                   for suffix in product((0, 1), repeat=n-k))
    keys = [b for b, _ in table]
    for bits in product((0, 1), repeat=len(fixed)):
        rest = target
        prefix = [0]*k
        for i, b in zip(fixed, bits):
            prefix[i] = b
            rest -= a[i]*b
        for i in selected:
            if rest >= a[i]:
                prefix[i] = 1
                rest -= a[i]
        for j in range(bisect_left(keys, rest), bisect_right(keys, rest)):
            yield tuple(prefix) + table[j][1]


def at(x):
    """Target-specific sublinear inverse, over all widths."""
    assert x > 0
    n = 1
    while 3**(n-1) <= x:
        for tail in product((0, 1), repeat=n-1):
            v = (1,)+tail
            b = f(v)
            for p in range(max(1, (x-3**n)//b+1), x//b+1):
                for u in solve_linear(v, x-p*b, 0):
                    w = tuple(2*int(d) for d in bin(p)[2:]) + tuple(2*a+c for a,c in zip(u,v))
                    yield w
                    yield tuple(2*(d%2)+d//2 for d in w)
            j = 0
            while (1<<j)*b <= x:
                t = 1<<j
                if x < (2*t+1)*3**n:
                    for u in solve_linear(v, x-t*b, t):
                        w = (3,)+(0,)*j+tuple(2*a+c for a,c in zip(u,v))
                        yield w
                        if not u[0]:
                            yield tuple(2*(d%2)+d//2 for d in w)
                j += 1
        n += 1


def tests():
    for s in range(1, 9):
        assert len({f(e) % (3**s) for e in product((-1, 0, 1), repeat=s)}) == 3**s
    small = list(all_words(81))
    assert {(x,w) for x in range(1,82) for w in at(x)} == set(small)
    assert len(set(at(17739))) == 260
    assert len(set(small)) == len(small)
    brute = {(value(w), w) for n in range(1, 9)
             for w in product(range(4), repeat=n)
             if w[0] and 0 < value(w) <= 81}
    assert set(small) == brute  # 2^(n-2) <= X gives n <= 8


if __name__ == "__main__":
    tests()
    census(3**9)
