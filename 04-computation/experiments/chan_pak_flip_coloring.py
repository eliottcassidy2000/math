"""Six-read Hamilton separators and the 3/5 odd-girth unit drawings."""
from itertools import combinations, permutations
from math import isqrt
from chan_pak_natural_count_actions import readings, board


FIRST = (3, 5, 10, 13, 19, 20)
SECOND = (3, 5, 10, 19, 22, 25)


def census():
    profiles = set(readings(board(5, code)) for code in range(1024))
    assert len(profiles) == 932
    group = [tuple(c ^ sum(((x >> i) & 1) << p[i] for i in range(5))
                   for x in range(32))
             for p in permutations(range(5)) for c in (0, 31)]

    def image(g, a):
        return tuple(sorted(g[i] for i in a))

    def separates(a):
        seen = set()
        for row in profiles:
            value = tuple(row[i] for i in a)
            if value in seen:
                return False
            seen.add(value)
        return True

    # A lexicographically minimal orbit representative has minimal prefixes.
    reps = [()]
    for k in range(1, 7):
        reps = [r+(i,) for r in reps for i in range(r[-1]+1 if r else 0, 32)
                if all(image(g, r+(i,)) >= r+(i,) for g in group)]
    assert [a for a in reps if separates(a)] == [FIRST, SECOND]
    assert [len({image(g, a) for g in group}) for a in (FIRST, SECOND)] == [120, 60]
    print("Six-test orbits", FIRST, SECOND, "sizes 120, 60")


def dist(a, b):
    return (a ^ b).bit_count()


def lengths():
    for a, expected in [(FIRST, 9), (SECOND, 11)]:
        paths = [[(i, j) for i, j in zip(w, w[1:])] for w in permutations(a)]
        assert min(sum(dist(i, j) for i, j in p) for p in paths) == expected
        legal = set()
        for p in paths:
            d = [dist(i, j) for i, j in p]
            if 3 in d:
                continue
            assert max(d) <= 4
            twos = [(i ^ j) for i, j in p if dist(i, j) == 2]
            if any(i != j and i & j for i, j in combinations(twos, 2)):
                continue
            w = tuple(i for i, j in p)+(p[-1][1],)
            if w[0] > w[-1]:
                continue
            if a == FIRST:
                e = set(tuple(sorted(edge)) for edge in p)
                A, B, C, D = (3, 20), (5, 10), (13, 19), (10, 20)
                u, v, z = (3, 5), (3, 10), (5, 20)
                if any(t <= e for t in ({D, B}, {D, A}, {A, z}, {B, v}, {C, D, u})):
                    continue
            legal.add(w)
        if a == SECOND:
            assert not legal
        else:
            assert legal == {(3, 19, 13, 5, 20, 10), (5, 13, 19, 3, 10, 20),
                             (10, 5, 13, 19, 3, 20)}
    print("Minimum bit costs 9, 11. Three planar itineraries up to reversal on FIRST.")


# Fixed-point interval arithmetic. Endpoints are numerator integers over SCALE.
SCALE = 10**12


class I:
    def __init__(self, lower, upper=None):
        if upper is None:
            self.lo = self.hi = lower*SCALE
        else:
            self.lo, self.hi = lower, upper

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        return I(self.lo+b.lo, self.hi+b.hi)

    def __sub__(self, b):
        return self+(-b)

    def __mul__(self, b):
        p = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(p)//SCALE, -(-max(p)//SCALE))

    def __truediv__(self, b):
        assert b.lo > 0
        return self*I(SCALE*SCALE//b.hi, -(-SCALE*SCALE//b.lo))

    def sqrt(self):
        assert self.lo >= 0
        return I(isqrt(SCALE*self.lo), isqrt(SCALE*self.hi)+1)


def drawings():
    half = I(1)/I(2)
    k = I(3).sqrt()*half
    r, s = I(2)/I(5), I(21).sqrt()/I(5)
    a = (-r*half+s*k, s*half+r*k)
    b = (I(91).sqrt()/I(10), -I(3)/I(10))
    c = (b[0], -b[1])
    d, e = (r, s), (-r, s)
    yield [a, b, c, d, e], (3, 19, 13, 5, 20, 10), (1, 1, 1, 1, -1), 92, 3

    def cubic(n):
        return ((60625*n-30000*SCALE)*n+26112*SCALE**2)*n-50176*SCALE**3

    t = I(953485842485, 953485842486)
    assert cubic(t.lo) < 0 < cubic(t.hi)
    r, s = I(3)/I(5), I(4)/I(5)
    y = (t+s*s)/(I(2)*s)
    x = (I(1)-y*y).sqrt()
    p = (t/(I(1)-t)).sqrt()
    ux, uy = r+(s-y)*p, x*p
    k = (I(4)/(ux*ux+uy*uy)-I(1)).sqrt()*half
    a, d, e = (x, y), (r, s), (-r, s)
    b = (-ux*half-uy*k, -uy*half+ux*k)
    c = (b[0]+ux, b[1]+uy)
    yield [a, b, c, d, e], (10, 5, 13, 19, 3, 20), (1, -1, 1, 1, 1), 86, 5


def verify_drawings():
    for vec, walk, weights, n_edges, girth in drawings():
        def point(m):
            return [sum((v[k] for i, v in enumerate(vec) if m >> i & 1), I(0))
                    for k in (0, 1)]

        def color(m):
            return sum(w for i, w in enumerate(weights) if m >> i & 1) % 3

        assert tuple(sorted(walk)) == FIRST
        # Unit length of the intended jumps follows algebraically in the note.
        edges = {(i, j) for i, j in combinations(range(32), 2) if dist(i, j) == 1}
        for i, j in zip(walk, walk[1:]):
            for k in range(32):
                if k & (i ^ j) == 0:
                    edges.add(tuple(sorted((i ^ k, j ^ k))))
        assert len(edges) == n_edges
        points = list(map(point, range(32)))
        for i, j in combinations(range(32), 2):
            x, y = [a-b for a, b in zip(points[i], points[j])]
            dsq = x*x+y*y
            assert dsq.lo > 0
            assert (dsq.lo <= SCALE <= dsq.hi) == ((i, j) in edges)
        assert all(color(i) != color(j) for i, j in edges)
        triangle = any(all(e in edges for e in combinations(t, 2))
                       for t in combinations(range(32), 3))
        assert triangle == (girth == 3)
        print("Odd girth", girth, "edges", n_edges, "unit walk", walk)


if __name__ == "__main__":
    lengths()
    verify_drawings()
    census()
