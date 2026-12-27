"""Exact local tables for CARRY.md. Only the Python standard library is needed."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def pack(t):
    """Count simple odd directed cycles pinned at their least vertex, then pack."""
    n = len(t)
    cycles = Counter()

    def walk(i, j, mask):
        choices = t[j] & ~((1 << i)-1)
        if choices >> i & 1 and mask.bit_count() % 2:
            cycles[mask] += 1
        choices &= ~mask
        while choices:
            bit = choices & -choices
            choices ^= bit
            walk(i, bit.bit_length()-1, mask | bit)

    for i in range(n):
        walk(i, i, 1 << i)

    @lru_cache(None)
    def dp(mask):
        if not mask:
            return (1,)
        first = mask & -mask
        coeff = list(dp(mask ^ first))
        for cycle, mult in cycles.items():
            if cycle & first and (cycle & mask) == cycle:
                for k, a in enumerate(dp(mask ^ cycle), 1):
                    if k == len(coeff):
                        coeff.append(0)
                    coeff[k] += mult*a
        return tuple(coeff)
    return dp((1 << n)-1)


def twin(mask, m):
    # Complete cross orientations on two triangles, with m intervening singles.
    t = [2,4,1,16,32,8]
    for i, j in product(range(3), repeat=2):
        if mask >> (3*i+j) & 1:
            t[i] |= 1 << (3+j)
        else:
            t[j+3] |= 1 << i
    t[:3] = [x | (((1 << m)-1) << 6) for x in t[:3]]
    t.extend(56+(1 << (m+6))-(1 << (j+7)) for j in range(m))
    return t


def star(mask):
    edges = [divmod(i, 3) for i in range(9) if not mask >> i & 1]
    return any(len({e[j] for e in edges}) <= 1 for j in (0,1))


def test_quadratic():
    for m in (0, 1, 2):
        defects = Counter()
        for mask in range(512):
            p = pack(twin(mask, m))
            ok = (len(p) == 3 and p[-1] == 1)
            if m:
                require(ok == (star(mask) or (mask == 0 and m == 1)))
            if not ok:
                continue
            s = p[1]-2
            defects[s] += 1
            if m == 0 and 0 < s <= 8:
                q = min(mask.bit_count(), 9-mask.bit_count())
                require((s,q) in ((4,1),(7,2)))
                require(star(mask if mask.bit_count() >= 5 else mask ^ 511))
            if m and mask:
                q = 9-mask.bit_count()
                require(s == [0,4,7,9][q]+q*(9*2**(m-1)-4))
        print("intervening singles", m, "defect:frequency", sorted(defects.items()))
        if not m:
            require(sorted(defects) == [0,4,7,9,10,11,12,14,17,18])


def active_core(edges):
    d = max(max(e) for e in edges)+1
    t = [(1 << (3*i+(j+1) % 3)) + (1 << (3*d))-(1 << (3*i+3))
         for i in range(d) for j in range(3)]
    for i,j in edges:
        t[3*i] ^= 1 << (3*j)
        t[3*j] ^= 1 << (3*i)
    return pack(t)


def test_cores():
    cases = [((0,1),(1,2)), ((0,1),(0,2)), ((0,2),(1,2)),
             ((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2))]
    values = []
    for edges in cases:
        p = active_core(edges)
        d = len(p)-1
        require(p[-1] == 1 and p[-2] == d+8)
        l = p[-3]-d*(d-1)//2-8*(d-2)
        values.append(l % 42)
        print("core", edges, "polynomial", p, "L", l, "mod 42", l % 42)
    require(values == [18,37,37,16,22,6])


def board(m, b):
    # The five old exterior vertices are 0..4, the new head is 5.
    rows = [54,12,24,49,34,6]
    t = [(r >> 1) + ((2**m-1) << 5)*(r & 1) for r in rows[1:]]
    t.extend(27 + 2**(5+m)-2**(6+j) for j in range(m))
    if b is None:
        return t
    rows = [v+((1-(b >> i & 1)) << len(t)) for i, v in enumerate(t)]+[b]
    order = [0,1,2,3,4,5+m]+list(range(5,5+m))
    return [sum(((rows[i] >> j) & 1) << k for k,j in enumerate(order))
            for i in order]


def flip(t, edges):
    t = t[:]
    for i, j in edges:
        t[i] ^= 1 << j
        t[j] ^= 1 << i
    return t


def delta(t):
    p = pack(t)
    if len(p) > 2:
        return None
    return (p[1] if len(p)>1 else 0) - (1 << (len(t)-3))


def test_exterior():
    for mask, cost, recipe in [(27,2,((0,2),(1,3))), (1,3,((0,1),(1,2),(1,3)))]:
        for m in (1,2):
            t = 2**(m-1)
            require(pack(board(m,None)) == (1,14*t,t))
            require(pack(board(m,mask)) == (1,28*t+int(mask==1),2*t))
            require(delta(flip(board(m,mask),recipe)) == 0)
        for c in range(cost):
            answers = []
            for edits in combinations(combinations(range(6),2),c):
                p, q = [delta(flip(board(m,mask),edits)) for m in (1,2)]
                if p is None or q is None:
                    continue
                # Delta(m)=p+(2^(m-1)-1)(q-p) for every m>=1.
                if p == q:
                    require(p != 0)
                    continue
                x, rem = divmod(q-2*p,q-p)
                if rem == 0 and x >= 4 and x & (x-1) == 0:
                    answers.append((x.bit_length(),edits))
            print("mask", mask, "exterior cost", c, "successes m>=3", answers)
            if mask == 1 and c == 2:
                require(len(answers) == 3 and all(m == 3 for m,e in answers))
            else:
                require(not answers)


def triangles(t, n):
    return sum((t[i] >> j & 1) == (t[j] >> k & 1) == (t[k] >> i & 1)
               for i,j,k in combinations(range(n),3))


def mixed():
    counts = Counter()
    for edge in combinations(range(6),2):
        p = flip(board(1,1),[edge])
        if len(pack(p)) >= 3:
            continue
        require(triangles(p,6) > 0)
        for outside in range(6):
            def value(a,b):
                return delta(flip(board(a+b+1,1), [edge,(outside,6+a)]))
            for a,b in product(range(3),repeat=2):
                if a+b < 2:
                    continue
                p = value(a,b)
                if p is None:
                    continue
                q = value(a+1,b) if a == 2 else p
                r = value(a,b+1) if b == 2 else p
                s = value(a+1,b+1) if a == b == 2 else q+r-p
                # Coefficients in (1, X-1, Y-1, (X-1)(Y-1)).
                t = (p,q-p,r-p,s-q-r+p)
                require(p != 0 and all(x*p >= 0 for x in t))
                counts[t] += 1
    print("mixed cases in shifted basis", sorted(counts.items()))


if __name__ == '__main__':
    test_quadratic()
    test_cores()
    test_exterior()
    mixed()
