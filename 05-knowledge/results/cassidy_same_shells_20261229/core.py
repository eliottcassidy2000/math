"""Local realization of the six signed lines. No Moore completion assumed."""
from collections import Counter, defaultdict
from itertools import combinations, product

# Erased slots (a,i) use classes A,C,B,E = 0,1,2,3.
# Exterior slots (a,i,x) lie on retained branch x. Heads are integers.

def construct(s):
    M = defaultdict(set)


    def add(x, y):
        assert x != y and y not in M[x]
        M[x].add(y)
        M[y].add(x)


    for p in range(57):
        add("root", p)
    for i in range(56):
        for a in range(4):
            add((a, i), 53+a)
        for a in (1, 2, 3):
            add((0, i), (a, i))
        for a in (2, 3):
            c = 0 if i < 3 else 3
            add((a, i), (1, c+(i-c+5-2*a) % (3 if i < 3 else 53)))
        add((2, i), (3, (i+8) % 56))

    d = [20, 15, 1, 40, 37, 13, 25, 31, 30, 49, 3, 5]
    for i in range(s):
        d[4*i+1] = d[4*i]
    parts = list(product(range(2), range(3)))
    sign = {}
    for a, i in parts:
        for x in range(53):
            y = (a, i, x)
            add(y, (a, i))
            add(y, x)
            sign[y] = 1-2*a
        for k in range(2):
            add((a, i, d[4*i+2*a+k]), (2+k, (i+1-2*k) % 3))


    def defect(source, target):
        a, i = source
        b, j = target
        k = int((j-i) % 3 != (1 if b == 0 else 2))
        return d[4*i+2*a+k]


    # The remaining intersections of the six B,E lines.
    for j, x, y, z in ((0,1,31,17), (1,48,24,42), (2,45,2,51)):
        if (j-1) % 3 < s:
            continue
        w = (2, j, x)
        add(w, x)
        add(w, (2, j))
        add(w, (3, (j+1) % 3))
        add(w, (0, (j-1) % 3, y))
        add(w, (1, (j-1) % 3, z))


    def head(x):
        return 53+x[0] if len(x) == 2 else x[2]


    # For each new matching, forbid all previously short paths.
    for u, v in combinations(parts, 2):
        if u[1] == v[1]:
            continue
        x, y = defect(u, v), defect(v, u)
        choices = {}
        for j in range(53):
            if j == x:
                continue
            row = u+(j,)
            near = {row}
            for _ in range(3):
                near |= {z for w in near for z in M[w]}
            choices[row] = [v+(k,) for k in range(53) if k != y and v+(k,) not in near]
        mate = {}

        def place(row, seen):
            for z in choices[row]:
                if z not in seen:
                    seen.add(z)
                    if z not in mate or place(mate[z], seen):
                        mate[z] = row
                        return True
            return False

        for row in choices:
            assert place(row, set())
        assert len(mate) == 52
        for z, row in mate.items():
            add(row, z)

    # Complete the six auxiliary lines and introduce all unmarked rows.
    others = []
    for k in range(53):
        neutral = sorted(y for y in M[k] if isinstance(y,tuple) and y not in sign)
        for a, i in product((2,3), range(3)):
            if not M[a,i] & M[k]:
                y = 3, len(neutral), k
                add(y,k)
                add(y,(a,i))
                neutral.append(y)
        while len(neutral)<50:
            y = 3, len(neutral), k
            add(y,k)
            neutral.append(y)
        others.append(neutral)

    # Fill the outstanding matching demands from twelve branches into signed rows.
    for k, neutral in enumerate(others[:12]):
        for u in parts:
            targets = [u+(z,) for z in range(53) if z!=k and not M[u+(z,)] & M[k]]
            needed = [y for y in neutral if not M[y] & M[u]]
            assert len(targets)==len(needed), (k,u,len(targets),len(needed))
            mate = {}
            choices = {}
            for y in needed:
                near = {w for z in M[y] for w in M[z]}
                choices[y] = [x for x in targets if x not in near and not M[x] & near]
            for y in choices:
                assert place(y, set())
            for x, y in mate.items():
                add(x, y)
    for x in sign:
        assert all((M[x] & M[k]) or head(x) == k for k in range(12))

    seen = set()
    for x, V in M.items():
        if isinstance(x, tuple):
            assert head(x) in V
            heads = [head(y) for y in V if isinstance(y, tuple)]
            assert head(x) not in heads and len(set(heads)) == len(heads)
            if len(x) == 3:
                assert sum(sign.get(y, 0) for y in V) == 0
        for y, z in combinations(V, 2):
            key = frozenset((y, z))
            assert z not in M[y] and key not in seen
            seen.add(key)

    # All pairs of the twelve marks have the required short routes.
    for i, j in combinations(product(range(4), range(3)), 2):
        assert (int(j in M[i]) + len(M[i] & M[j])) == 1
    for i in product(range(4), range(3)):
        assert len(M[i]) == 57
    for u, v in combinations(parts, 2):
        size = sum(sum(y in sign and y[:2] == v for y in M[u+(k,)]) for k in range(53))
        assert size == (0 if u[1] == v[1] else 52)
    for y in list(sign) + sum(others[:12], []):
        for i in parts:
            assert (int(i in M[y]) + len(M[i] & M[y])) == 1
    degree = Counter(sum(y in sign for y in M[x]) for x in sign)
    assert degree == Counter({0:s, 2:12-2*s, 4:306+s})
    assert len(M) == 3250
    print("s =", s, "edges =", sum(map(len, M.values()))//2, "induced degrees =", sorted(degree.items()))


for s in range(4):
    construct(s)
print("No triangles or squares. All branch pairs partial matchings.")
print("Twelve full marks, 12 x 52 signed edges, zero signed neighbor sums.")
print("918 exterior rows have all six marked routes.")
