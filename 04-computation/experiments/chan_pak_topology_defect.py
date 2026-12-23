"""The sevenfold coarsening bound. Exact small terminal boards and marked flips."""
from functools import lru_cache
from chan_pak_consecutive_tripling import paths


def mark(z, bits):
    return (2*bits,) + tuple(2*r+1-((bits >> i) & 1) for i, r in enumerate(z))


def singles(k, z=()):
    for _ in range(k):
        z = (2**(len(z)+1)-2,) + tuple(2*r for r in z)
    return z


def read(y):
    n = len(y)
    mask = (1 << n)-1

    @lru_cache(None)
    def start(s, i):
        if not (s >> i) & 1:
            return 0
        if s == 1 << i:
            return 1
        return sum(start(s ^ (1 << i), j) for j in range(n) if s & y[i] & (1 << j))

    def count(s):
        return sum(start(s, i) for i in range(n)) if s else 1

    t = count(mask)
    assert start(mask, 0)
    e = sum(end_y(y, mask ^ 1, i) for i in range(1, n) if not (y[0] >> i) & 1)
    L = sum(start(s, 0)*count(mask ^ s) for s in range(1, mask+1, 2))
    return t, e, L-t


@lru_cache(None)
def end_y(y, s, i):
    if s == 1 << i:
        return 1
    return sum(end_y(y, s ^ (1 << i), j) for j in range(len(y))
               if s & (1 << j) and y[j] & (1 << i))


def word(w):
    return mark(singles(len(w)), int(w[::-1], 2))


def run():
    outputs = set()
    for core in ((2, 4, 1), (2, 4, 9, 3)):
        for l in range(4):
            z = singles(l, core)
            for bits in range(1, 1 << len(z)):
                if l and bits % 2 == 0:
                    continue
                last = bits >> l
                if last == 0 or last == (1 << len(core))-1:
                    continue
                t, e, d = read(mark(z, bits))
                if d+3*e <= 9:
                    outputs.add(3*t+2*d)
    print("Nontransitive terminal cases", sorted(outputs))
    assert not any(q >= 35 and q % 7 == 0 and q % 3 for q in outputs)
    chart = {}
    for b in range(1, 16, 2):
        w = bin(b)[2:]
        t, e, d = read(word(w+'0'))
        if d in (2, 4):
            chart[w] = d
    assert chart == {'11': 2, '101': 2, '1001': 4}
    for w, h, new in [('1011000', 169, 259), ('1100', 23, 37)]:
        y = word(w)
        t, e, d = read(y)
        a = mark(y, 1)
        assert paths(mark(a, 0)) == h == 2*t-e+d
        assert paths(mark(a, 1)) == new == 3*t+2*d
        print(w, h, new, 'defect', 2*new-3*h)


if __name__ == '__main__':
    run()
