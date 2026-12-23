"""Check the two-apex interior trade by orbits and ordinary Hamilton path DP."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations


N = 11
SQUARES = {i*i % N for i in range(1,N)}
PAL = tuple(tuple((u*i+v)%N for i in range(N)) for u in SQUARES for v in range(N))
FULL = (1 << N)-1


def elements(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask -= low


def deck(mask, r, group=PAL):
    def canon(s):
        return min(tuple(sorted(t[i] for i in s)) for t in group)
    return Counter(canon(s) for s in combinations(elements(mask),r))


def rows(a,b):
    d = [sum(1 << ((i+j)%N) for j in SQUARES) for i in range(N)]
    for k,v in enumerate((a,b)):
        for i in elements(FULL ^ v):
            d[i] |= 1 << (N+k)
    return tuple(d)+(a | (1 << (N+1)), b)


def paths(out):
    n = len(out)

    @lru_cache(None)
    def count(i,s):
        if not s:
            return 1
        return sum(count(j,s ^ (1 << j)) for j in elements(out[i] & s))

    return sum(count(i,((1 << n)-1) ^ (1 << i)) for i in range(n))


def cover_vector(out):
    # h[S] from last-vertex DP. Unordered path covers split off the
    # unique block containing the lowest-numbered vertex in each subset.
    size = 1 << len(out)
    incoming = [sum(1 << i for i,row in enumerate(out) if row >> j & 1)
                for j in range(len(out))]
    dp = [[0]*len(out) for _ in range(size)]
    h = [0]*size
    for s in range(1,size):
        for i in elements(s):
            rest = s ^ (1 << i)
            dp[s][i] = sum(dp[rest][j] for j in elements(incoming[i] & rest)) if rest else 1
        h[s] = sum(dp[s])
    prev = h
    coeff = [h[-1]]
    for r in range(2,len(out)+1):
        d = [0]*size
        for s in range(1,size):
            if s.bit_count() < r:
                continue
            other = s & (s-1)
            m = other
            while m:
                d[s] += h[s ^ m]*prev[m]
                m = (m-1) & other
        prev = d
        coeff.append(d[-1])
    return coeff


def crossed(a):
    # x -> D -> y -> x. The contacts to x,y are 0,1 respectively.
    out = list(rows(a,a))
    x,y = 1 << (N+2), 1 << (N+3)
    for j in range(N):
        out[j] |= y
    out[N+1] |= y
    return out+[FULL | (3 << N), x | (1 << N)]


def zeros(n):
    out = list(rows(31,31))
    for _ in range(n):
        for j in range(len(out)):
            if j not in (N,N+1):
                out[j] |= 1 << len(out)
        out.append(3 << N)
    return out


def seven():
    # Edge template from the earlier guard-zero prefix.
    edges = [(j,i) if (85298 >> k)&1 else (i,j)
             for k,(i,j) in enumerate(combinations(range(7),2))]
    group = tuple(p for p in permutations(range(7))
                  if all((p[i],p[j]) in edges for i,j in edges))
    assert len(group) == 21
    for r in (1,2):
        assert deck(11,r,group) == deck(13,r,group)
    assert deck(11,3,group) == Counter({(0,1,3):1})
    assert deck(13,3,group) == Counter({(0,1,5):1})


def main():
    seven()
    assert len(set(PAL)) == 55
    for r in (1,2,3):
        assert deck(31,r) == deck(79,r)
    assert deck(31,3) == Counter({(0,1,2):4, (0,1,3):3, (0,1,5):3})
    assert deck(31,4) != deck(79,4)
    print("Triples", deck(31,3))
    for toggle,low in ((0,2809217),(FULL,3709847)):
        pair = tuple(paths(rows(a,a^toggle)) for a in (31,79))
        assert pair == (low,low+144)
        print("Complement second row", bool(toggle), "counts", pair)
    lo,hi = (cover_vector(rows(a,a)) for a in (31,79))
    delta = [b-a for a,b in zip(lo,hi)]
    assert delta == [144,-312,-904,-400,-40]+[0]*8
    print("Unordered cover differences", delta)
    assert tuple(paths(crossed(a)) for a in (31,79)) == (69171101,69170909)
    assert tuple(paths(zeros(n)) for n in range(1,4)) == (11131147,38211973,122537305)
    print("Paley 7 fails the triple test, Paley 11 passes")


if __name__ == '__main__':
    main()
