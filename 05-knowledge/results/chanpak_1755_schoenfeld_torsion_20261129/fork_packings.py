"""Cycle-packing contribution to both signed gains under the common contact."""
from functools import cache

from fork_modules import cube


def cycles(rows):
    n = len(rows)
    full = (1 << n) - 1
    count = [0] * (1 << n)
    for start in range(n):
        first = 1 << start
        base = (full ^ (first-1))
        dp = [[0] * n for _ in range(1 << n)]
        dp[first][start] = 1
        for mask in range(first, full+1, 2*first):
            # The explicit loop below visits every superset with least bit first.
            for last, ways in enumerate(dp[mask]):
                if not ways:
                    continue
                if mask.bit_count() >= 3 and mask.bit_count() % 2 and rows[last] & first:
                    count[mask] += ways
                choices = rows[last] & base & ~mask
                while choices:
                    bit = choices & -choices
                    dp[mask | bit][bit.bit_length()-1] += ways
                    choices ^= bit
    return count


def packing_counts(rows):
    counts = cycles(rows)
    n = len(rows)
    width = n//3 + 1

    @cache
    def cover(mask):
        if not mask:
            return (1,) + (0,) * (width-1)
        bit = mask & -mask
        totals = list(cover(mask ^ bit))
        sub = mask
        while sub:
            if sub & bit and counts[sub]:
                for b, val in enumerate(cover(mask ^ sub)[:-1],1):
                    totals[b] += counts[sub] * val
            sub = (sub-1) & mask
        return tuple(totals)

    counts_by_length = tuple(sum(v for m,v in enumerate(counts) if m.bit_count()==k)
                             for k in range(3,n+1,2))
    triangles = {tuple(i for i in range(n) if m & (1<<i)) for m,c in enumerate(counts)
                 if c and m.bit_count()==3}
    return counts_by_length, cover((1<<n)-1), triangles


def main():
    models = list(cube())
    core_triangles = []
    for append in (False, True):
        triangles = []
        for i in (0,2,4):
            rows = models[i]
            if append:
                rows = tuple(r | ((not (238 & (1<<v))) << 10) for v,r in enumerate(rows)) + (238,)
            lengths, sizes, tri = packing_counts(rows)
            print(i, len(rows), 'odd cycles by length', lengths, 'packings by size', sizes)
            height = sum((1<<k)*val for k,val in enumerate(sizes))
            assert height == ((15665,15667,15523) if append else (1701,1755,1755))[(0,2,4).index(i)]
            triangles.append(tri)
        if append:
            links = [b-a for a,b in zip(core_triangles,triangles)]
            assert links[0] == links[1] == links[2] and len(links[0]) == 12
            for i in [1,2]:
                minus, plus = triangles[0]-triangles[i], triangles[i]-triangles[0]
                print('exchanged triangles',i,sorted(minus),sorted(plus))
        else:
            core_triangles = triangles


if __name__ == '__main__':
    main()
