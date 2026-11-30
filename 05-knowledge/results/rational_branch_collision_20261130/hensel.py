"""First Hensel step for all degree-eight pencil and collision incidences."""
from collections import Counter
from functools import lru_cache

from level import FACTORS, FIBERS, normalized, pencils_at, projective_forms


def mul(a, b):
    out = [0] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


@lru_cache(None)
def root_table(degree):
    return {normalized(mul(s,s)):s for s in projective_forms(degree)}


def shifts(v, degree):
    return [[0]*i + list(v) + [0]*(degree-i) for i in range(degree+1)]


def dimension(columns, rhs):
    pivots = {}
    def remainder(c):
        c = [x % 5 for x in c]
        for j in range(len(c)):
            if c[j]:
                if j not in pivots:
                    return j, c
                c = [(a-c[j]*b)%5 for a,b in zip(c,pivots[j])]
        return -1, c
    for c in columns:
        j, v = remainder(c)
        if j >= 0:
            inv = pow(v[j], -1, 5)
            pivots[j] = [(x*inv)%5 for x in v]
    return -1 if remainder(rhs)[0]>=0 else len(columns)-len(pivots)


def solve(alloc, pencil, collision):
    fields = [[1] for _ in range(4)]
    for f,j in zip(FACTORS, alloc):
        fields[j] = mul(fields[j], f)
    pp, qq = pencil[:9], pencil[9:]
    rows, columns = [], []
    for j,(m,n) in enumerate(FIBERS):
        f = [m*p+n*q for p,q in zip(pp,qq)]
        g = mul(fields[j],mul(collision,collision)) if j==0 else fields[j]
        d = (9-len(g))//2
        candidates = [s for s in root_table(d).values() if normalized(mul(g,mul(s,s)))==normalized(f)]
        assert len(candidates) == 1
        s = candidates[0]
        base = mul(g,mul(s,s))
        pos = next(i for i,x in enumerate(base) if x%5)
        scalar = f[pos]*pow(base[pos],-1,5)%5
        assert all((a*scalar-b) % 5 == 0 for a,b in zip(base,f))
        rows.extend([(a*scalar-b)//5 for a,b in zip(base,f)])
        for direction in shifts(mul(g,s),d):
            columns.append([0]*(j*9)+direction+[0]*((3-j)*9))
        if j==0:
            for direction in shifts(mul(mul(fields[j],collision),mul(s,s)),1):
                columns.append(direction+[0]*27)
    for coord in [0,1]:
        for i in range(9):
            columns.append([int(k%9==i)*FIBERS[k//9][coord] for k in range(36)])
    return dimension(columns,rows)


def main():
    grouped = []
    for collision in [(-r,1) for r in range(5)]+[(1,0)]:
        states = pencils_at(8,collision)
        assert len(states) == len({pencil for _,pencil in states}) == 14
        dims = Counter()
        for alloc,pencil in states:
            dim = solve(alloc,pencil,collision)
            dims[dim] += 1
            if dim >= 0:
                # Exactly one quartic seed part in Q; all other factors in one finite fiber.
                assert sum(len(f)-1 for j,f in zip(alloc,FACTORS) if j == 0) == 4
                assert len(set(alloc)) == 2 and 0 in alloc
                assert alloc[2] == alloc[3]
        assert dims == {-1:10, 2:2, 3:2}
        grouped.append(dims)
        print(collision, sorted(dims.items()),flush=True)
    return grouped


if __name__ == '__main__':
    main()
