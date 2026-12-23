"""Exact four-contact trade and reversible square-walk coding."""
from functools import reduce
from itertools import product
from math import comb, isqrt

from chan_pak_two_apex_prefix_transport import ext, resp, stats, total
from chan_pak_splice_direct_dp import paths

ROWS = (166,236,248,241,227,64,129,32)
MASKS = (106,116)
ANGLE = (0,3,1,2)
TURN = (0,1,0,-1)


def det(x,y):
    return (x >> 1)*(y & 1) - (x & 1)*(y >> 1)


def area(w):
    return sum(det(i,j) for i,j in zip(w,w[1:]))


def balance(word):
    """Reverse one prefix and insert two zeros. The second index is 0 or 1."""
    w = tuple(word)
    n = len(w)
    edges = [0]+[det(i,j) for i,j in zip(w,w[1:])]+[0]
    a = sum(edges)
    for i in range(n+1):
        if not a:
            return w[:i][::-1]+(0,0)+w[i:], (i,0)
        b = a-edges[i]-edges[i+1]
        if a*b < 0:
            return w[:i][::-1]+(0,w[i],0)+w[i+1:], (i,1)
        a = b
    raise AssertionError(w)


def recover(w,mark):
    i,j = mark
    assert w[i] == w[i+j+1] == 0
    return w[:i][::-1] + w[i+1:i+1+j] + w[i+j+2:]


def population(n):
    return comb(2*n,n) + (comb(2*n,n-1) if n else 0) + (comb(n,n//2) if n%2 else 0)


def capacity(n):
    m = n
    while population(m) < 4**n:
        m += 1
    return m


def completions(remaining,angle,s):
    """At most three possible signed sums before closing the walk."""
    result = 0
    for final in (-1,0,1):
        d = final-s
        if abs(d) > remaining:
            continue
        count = comb(2*remaining,remaining+d)
        if final:
            no_idle = comb(remaining,(remaining+d)//2) if (remaining+d)%2 == 0 else 0
            count = (count-no_idle)//2
            if (angle+d-final)%4 == 0:
                count += no_idle
        result += count
    return result


def options(remaining,last,s):
    for x,a in enumerate(ANGLE):
        t = s+TURN[(a-last)%4]
        yield x,a,t,completions(remaining,a,t)


def unrank(n,index):
    """Zero-based lexicographic order on the words of area zero."""
    if index < 0 or index >= population(n):
        raise ValueError(index)
    w = []
    last = s = 0
    for k in range(n-1,-1,-1):
        for x,a,t,count in options(k,last,s):
            if index < count:
                w.append(x)
                last,s = a,t
                break
            index -= count
    assert not area(w)
    return tuple(w)


def rank(w):
    last = s = index = 0
    for i,v in enumerate(w):
        for x,a,t,count in options(len(w)-1-i,last,s):
            if v == x:
                last,s = a,t
                break
            index += count
    if area(w):
        raise ValueError(w)
    return index


def prefix_vectors():
    reverse = sum((1-((ROWS[i] >> j)&1)) << k for k,(i,j) in enumerate(
        (i,j) for i in range(8) for j in range(i+1,8)))
    hist = stats(8,reverse)
    return [ext(resp(hist,m,32)+resp(hist,32,m),0) for m in MASKS]


def heights(prefix,w):
    return tuple(total(reduce(ext,w+(0,0),v)) for v in prefix)


def adjacency(mask,w):
    w = (0,)+w+(0,0)
    n = 8+len(w)
    rows = [r | ((1 << n)-256) for r in ROWS]
    rows.extend((1 << n)-(2 << i) for i in range(8,n))
    rows += [mask | (2 << n),32]
    for i,d in enumerate(w,8):
        rows[n] |= (d >> 1) << i
        rows[n+1] |= (d&1) << i
    for i in range(n):
        for j in (n,n+1):
            if not (rows[j] >> i & 1):
                rows[i] |= 1 << j
    assert all(((rows[i] >> j)^(rows[j] >> i))&1 for i in range(n+2) for j in range(i))
    return rows


def certificate(p):
    x,y = p
    assert all((i-j)%2 == 0 for i,j in zip(x,y))
    d = tuple((j-i)//2 for i,j in zip(x,y))
    assert d == (0,1,1,2,-1,0,0,-1,0,-2,0,0,
                 0,-1,-1,-2,1,2,0,1,0,0,0,0)
    assert total(d) == 1
    assert min(x[3],y[3]) > 0
    for i in range(4):
        assert total(ext(d,i)) == 1-det(i,3)
        for j in range(4):
            z = ext(tuple(a-b for a,b in zip(ext(d,i),d)),j)
            assert not any(a for k,a in enumerate(z) if k%12 not in (3,5,9,11))
            a,b,c,e,f,g,h,k = (z[t] for t in (3,5,9,11,15,17,21,23))
            assert a+b+c+e == f+g+h+k == 0
            assert a+b+f+h == a+c+f+g == 0
            assert a+f == -det(i,j)


def main():
    p = prefix_vectors()
    certificate(p)
    for n in range(8):
        count = 0
        for w in product(range(4),repeat=n):
            z,mark = balance(w)
            assert area(z) == 0 and recover(z,mark) == w
            if n <= 5:
                x,y = heights(p,w)
                assert y-x == 2*(1-area(w))
            if not area(w):
                assert rank(w) == count and unrank(n,count) == w
                count += 1
        assert count == population(n)
        print(n,count,capacity(n))
    for n in range(1,501):
        assert completions(n,0,0) == population(n)
        if n in (23,61,105,365,500):
            w = unrank(capacity(n),4**n-1)
            assert rank(w) == 4**n-1 and not area(w)
    for w in [(), (2,3,1), (1,3,2), (2,2,2)]:
        h = heights(p,w)
        assert h == tuple(paths(adjacency(m,w)) for m in MASKS)
        print(w,h)
    assert h == (627377,627379)
    assert all(q % d for q in h for d in range(2,isqrt(q)+1))


if __name__ == "__main__":
    main()
