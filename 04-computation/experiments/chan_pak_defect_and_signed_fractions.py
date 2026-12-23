"""Independent finite controls for the signed apex and the deletion bounds."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product


def check(ok):
    if not ok:
        raise ArithmeticError("failed exact control")


def code(u, s):
    out = ''
    for _ in range(s):
        out += str(u % 2)
        u = u*(u+1)//2 - 4
    return out


def board(n, beats):
    a = [0]*n
    for i, j in combinations(range(n), 2):
        if beats(i, j):
            a[i] |= 1 << j
        else:
            a[j] |= 1 << i
    return a


def path_count(w):
    n = 1+len(w)
    a = board(n, lambda i,j: i != 0 or w[j-1] == '1')

    @lru_cache(None)
    def paths(i, mask):
        if not mask:
            return 1
        return sum(paths(j, mask ^ (1 << j)) for j in range(n)
                   if (mask & a[i]) >> j & 1)
    return sum(paths(i, (1 << n)-1-(1 << i)) for i in range(n))


def g(w):
    if not w:
        return 1
    v = w//2
    return g(v) + (v + v%2 if w%2 == 0 else 0)


def words():
    for s in range(1,10):
        check(len({code(u,s) for u in range(1 << s)}) == 1 << s)
    check(code(-4,12) == '001'*4 and code(-26,6) == '011100')
    check(code(6,4)=='0111' and code(1,23)=='11'+'100'*7)
    for s in range(7):
        for word in product('01',repeat=s):
            w = ''.join(word)
            check(path_count(w)==g(int('0'+w,2)))
    sample = []
    for r in range(20):
        w = '11'+'100'*r
        h = g(int(w,2))
        check(49*h==150*8**r+28*r-101)
        if r<=3:
            check(path_count(w)==h)
            sample.append(h)
    check(sample[:3]==[1,23,195])
    check(path_count('0111')==1 and path_count('011100')==23)
    print('signed cycle family',sample)


def triangles(a, mask):
    for i,j,k in combinations((i for i in range(len(a)) if mask>>i&1),3):
        if (a[i]>>j&1)==(a[j]>>k&1)==(a[k]>>i&1):
            yield (1<<i)|(1<<j)|(1<<k)


def reach(a, mask, i):
    seen = 1<<i
    while True:
        z = seen
        for j in range(len(a)):
            if seen>>j&1:
                z |= a[j]&mask
        if z==seen:
            return z
        seen = z


def strong(a, mask):
    return all(reach(a,mask,i)==mask for i in range(len(a)) if mask>>i&1)


def middle():
    # Four ordered directed triangles. Arc direction from last block to first.
    def wins(i,j):
        if i//3==j//3:
            return j==i+1
        return not (i//3==0 and j//3==3)
    a = board(12,wins)
    mask = (1<<12)-1
    check(strong(a,mask))
    check(not strong(a,mask^7))
    check(strong(a,mask^(7<<6)))
    # Removing an endpoint block can break strong connectivity on a variant.
    b = board(12,lambda i,j: wins(i,j) if i//3!=0 or j//3==0 else j//3==1)
    check(strong(b,mask) and not strong(b,mask^(7<<3)))
    check(strong(b,mask^(7<<6)) and not strong(b,mask^7))
    print('middle component test and endpoint counterexample pass')


def return_path():
    # Three long paths with an extra transitive set closing the path.
    for m in (10,13,16):
        n=m+5
        a=board(n,lambda i,j: j==i+1 if j<=m else i>=m//2)
        mask=(1<<n)-1
        check(strong(a,mask))
        # A shortcut via an extra vertex cannot reach any later path vertex.
        dist={0:0}
        for i in range(n):
            for v in [v for v in dist if dist[v]==i]:
                for w in range(n):
                    if a[v]>>w&1:
                        dist.setdefault(w,i+1)
        check(dist[m]==m)
        triples=set(triangles(a,mask))
        check(all((7<<i) in triples for i in range(m-1)))
        # All additional vertices are between the first and last.
        check(all(a[m]>>v&1 and a[v]&1 for v in range(m+1,n)))
    print('shortest path controls',10,13,16)


def overlap():
    # Seven row vertices and 100 exterior vertices. Each initial designated
    # triangle uses two outermost exterior vertices, leaving 43 wins and
    # 43 losses per row in the remainder.
    q = 7
    a = board(107, lambda i,j: i>=q or j<57)
    mask = (1<<len(a))-1
    initial = [(1<<i)|(1<<(7+i))|(1<<(100+i)) for i in range(7)]
    alt = [(1<<i)|(1<<(15+i))|(1<<(92+i)) for i in range(7)]
    check(sum(initial).bit_count()==21)
    check(sum(alt).bit_count()==21)
    for t in initial+alt:
        check(list(triangles(a,t))==[t])
    check(strong(a,mask))
    exterior = mask ^ sum(initial)
    check(not any(triangles(a,exterior)))
    check(all((a[i]&exterior).bit_count()==43 for i in range(7)))
    target=exterior & ~sum(alt)
    active=[0]*len(a)
    for t in alt:
        touched=0
        for tri in triangles(a, mask^t):
            touched |= tri
            if touched&target==target:
                break
        for i in range(len(a)):
            active[i] += touched>>i&1
    check(all(active[i]>=6 for i in range(len(a)) if target>>i&1))
    print('seven simultaneously free rows',target.bit_count(),'checked columns')


if __name__ == '__main__':
    check(5**13>2**30 and 5**5<2**12 and 7**13>2**36)
    check(1+Fraction(2,98)+Fraction(2,15)<Fraction(7,6))
    words()
    middle()
    return_path()
    overlap()
