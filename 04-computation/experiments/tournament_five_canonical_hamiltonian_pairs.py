"""Hamiltonian pairs, affine markings and a split-preserving square root of converse."""
from collections import Counter
from itertools import permutations, product
import tournament_five_alternating_module as field

V = tuple(range(5))
PERMS = tuple(permutations(V))
tau = 2 ^ field.conjugate(2)
check = field.check


def rotate(p):
    return min(p[i:]+p[:i] for i in V)


def key(t, p, q, cycle):
    w = tuple(int((p[i], p[(i+2) % 5]) in t) for i in V)
    if cycle:
        w = rotate(w)
    if p == q:
        return cycle, w, 0
    for g in PERMS:
        if {(g[i], g[j]) for i, j in t} != t:
            continue
        r = tuple(g[i] for i in p)
        if (rotate(r) if cycle else r) != q:
            continue
        moved = [i for i in V if g[i] != i]
        a = moved[0]
        if len(moved) == 3:
            h = 1 if (a, g[a]) in t else -1
        else:
            check(not cycle and len(moved) == 5)
            b = a
            for h in range(1, 5):
                b, = [c for c in V if (b, c) in t and
                      sum((c, d) in t and (d, b) in t for d in V) == 1]
                if b == g[a]:
                    break
            check(b == g[a])
        return cycle, w, h
    raise ArithmeticError("different path orbits")


def inventory():
    data = {}
    seen = set()
    for bits in product(range(2), repeat=10):
        pairs = [(i, j) for i in V for j in V if i < j]
        t = frozenset(e if b else e[::-1] for e, b in zip(pairs, bits))
        if t in seen:
            continue
        images = [frozenset((g[i], g[j]) for i, j in t) for g in PERMS]
        seen.update(images)
        aut = [g for g, tt in zip(PERMS, images) if t == tt]
        objects = set()
        for p in PERMS:
            if all(e in t for e in zip(p, p[1:])):
                c = (p[4], p[0]) in t
                objects.add((c, rotate(p) if c else p))
        rev = {(b, a) for a, b in t}
        for c, p in objects:
            def record(p, q, t):
                return key(t, rotate(p) if c else p, rotate(q) if c else q, c)
            copies = [tuple(g[i] for i in p) for g in aut]
            for q in {rotate(a) if c else a for a in copies}:
                k = record(p, q, t)
                r = record(p[::-1], q[::-1], rev)
                check(data.setdefault(k, r) == r)
                for g in PERMS:
                    pp, qq = (tuple(g[i] for i in s) for s in (p, q))
                    check(record(pp, qq, {(g[i], g[j]) for i, j in t}) == k)
    check(len(seen) == 1024 and all(data[v] == k for k, v in data.items()))
    return data


def special(d):
    return (2, 1) if d % 5 in (1, 4) else (0, 2)


def moving(d, u=0, v=0):
    a, b = special(d)
    return (a+u) % 3, (b+v) % 3, d % 5


def axis(j, bit):
    return (None, j, 0) if bit else (j, None, 0)


def encode(k):
    cycle, w, h = k
    if cycle:
        major = int(sum(w) >= 3)
        rare = [i for i in V if w[i] != major]
        if h:
            return moving(h)
        if not rare:
            return (1, 0, 0) if major else (None, None, 0)
        if len(rare) == 1:
            return axis(2, major)
        if (rare[0]-rare[1]) % 5 in (1, 4):
            return moving(2*(-1)**major)
        return 2*major, (2*major+2) % 3, 0
    if h:
        if w == (0, 1, 0, 1, 1):
            return moving(h, -1, 1)
        if w == (1, 0, 1, 0, 0):
            return axis(1, int(h < 0))
        sign = {(1, 1, 0, 0, 0): 1, (0, 1, 1, 0, 0): -1}[w]
        return moving(h*(1 if sign == h else 2), 1, -1)
    pairs = [(w[0], w[2]), (w[4], w[3])]
    u, v = (a ^ b for a, b in pairs)
    if u or v:
        i = 0 if u else 1
        bit = pairs[i][0]
        sig = (-1)**pairs[1-i][bit]
        return moving((1+w[1])*(-1)**bit, sig*u, sig*v)
    bits = (w[0], w[4], w[1])
    if len(set(bits)) == 1:
        return axis(0, bits[0])
    majority = int(sum(bits) >= 2)
    j = bits.index(1-majority)
    return j, (j+majority) % 3, 0


def phase(t):
    a, b, d = t
    x = 0 if a is None else field.power(tau, a)
    y = 0 if b is None else field.mul(field.power(tau, b), field.C5[d])
    return field.normed((x, y))


def rev(t):
    a, b, d = t
    return a, b, -d % 5


def turn(t, repair=True):
    a, b, d = t
    if a is None or b is None:
        if repair:
            return b, a, 0
        return None if b is None else -b % 3, None if a is None else -a % 3, 0
    z = (-b % 3, -a % 3)
    if d and repair:
        p, q = special(d)
        m, n = special(2*d), (-q % 3, -p % 3)
        z = {m: n, n: m}.get(z, z)
    return (*z, 2*d % 5)


def reroute(t):
    for bit in (0, 1):
        x, y = axis(1, bit), moving(2*(-1)**bit)
        if t in [x, y]:
            return y if t == x else x
    return t


def main():
    data = inventory()
    check(Counter(k[0] for k in data) == {0: 42, 1: 10})
    check(Counter(k[0] for k in data if k[2] == 0) == {0: 32, 1: 8})
    check(Counter(k[0] for k in data if data[k] == k) == {0: 8, 1: 8})
    print("nonzero shifts", sorted((int(b), ''.join(map(str, w)), h) for b, w, h in data if h))
    phi = {k: encode(k) for k in data}
    check(len(set(map(phase, phi.values()))) == 52)
    sym = {}
    for k, t in phi.items():
        s = field.arrows(*phase(t))
        size = sum({(p[i], p[j]) for i, j in s} == s for p in PERMS)
        sym[t] = (size > 1)
        check(sym[t] == k[0], t, k, size)
        check(phase(turn(t, False)) == field.S(phase(t)))
        check(phase(rev(t)) == field.S(field.S(phase(t))))
        check(turn(turn(t)) == rev(t))
    check(all(sym[t] == sym[turn(t)] for t in sym))
    changed = {t for t in sym if turn(t) != turn(t, False)}
    check(len(changed) == 12)
    check(changed == {t for t in sym if sym[t] != sym[turn(t, False)]})
    check(Counter(sym[t] for t in sym if t == rev(t)) == {False: 10, True: 6})
    bad = [k for k in data if phi[data[k]] != rev(phi[k])]
    check(Counter(k[0] for k in bad) == {0: 2, 1: 2})
    psi = {k: reroute(t) for k, t in phi.items()}
    check(len(set(psi.values())) == 52 and all(psi[data[k]] == rev(psi[k]) for k in data))
    check(set(bad) == {k for k in data if k[0] != sym[psi[k]]})
    print("exceptional keys", sorted(bad))
    print("split-preserving square root changes", len(changed))
    check(all(decode(t) == k for k, t in phi.items()))
    for j in range(5):
        words = list(product((-1, 0, 1), repeat=j))
        for base, mode in [(phi, 0), (psi, 1)]:
            def lift(k, w):
                sign = next((x for x in w if x), 0)
                return (base[k] if not sign else phi[k] if sign > 0 else rev(phi[data[k]])), w
            pairs = {(k, w): lift(k, w) for k in data for w in words}
            check(len(set(pairs.values())) == 52*3**j)
            check(sum(sym[t] != k[0] for (k, w), (t, _) in pairs.items()) == 4*mode)
            check(sum(pairs[data[k], tuple(-a for a in w)][0] != rev(t)
                      for (k, w), (t, _) in pairs.items()) == 4*(1-mode))
    print("inverse checked, converse and split checks through depth four")


def decode(t):
    a, b, d = t
    def cycle(s, h=0, flip=0):
        return True, rotate(tuple(int(x) ^ flip for x in s)), h
    def path(s, h=0):
        return False, tuple(map(int, s)), h
    if not d:
        if (a, b) in [(None, None), (1, 0)]:
            return cycle("00000", flip=int(a == 1))
        if a is None or b is None:
            i = int(a is None)
            j = b if i else a
            if j == 2:
                return cycle("00001", flip=i)
            if j == 1:
                return path("10100", (-1)**i)
            return path([i]*5)
        if (b-a) % 3 == 2:
            return cycle("00101", flip=int(a == 2))
        r, s, c = [int(i == a)^((b-a) % 3) for i in range(3)]
        return path([r, c, r, s, s])
    m, n = special(d)
    u, v = (a-m) % 3, (b-n) % 3
    sign = 1 if d in (1, 2) else -1
    c = int(d in (2, 3))
    if not (u or v):
        return cycle("00011", flip=int(sign < 0)) if c else cycle("00101", sign)
    if (u, v) == (2, 1):
        return path("01011", d)
    if (u, v) == (1, 2):
        return path("11000" if sign*(-1)**c == 1 else "01100", sign)
    i = int(not u)
    s = int((u or v) == 2)
    r = [0, 0]
    r[1-i] = s
    w = [r[0], c, r[0]^int(bool(u)), r[1]^int(bool(v)), r[1]]
    if sign < 0:
        w = [w[2], w[1], w[0], w[4], w[3]]
    return path(w)


if __name__ == '__main__':
    main()
