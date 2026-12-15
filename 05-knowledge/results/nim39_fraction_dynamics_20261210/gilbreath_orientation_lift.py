"""Run python3 -B gilbreath_orientation_lift.py."""
from itertools import product
from math import isqrt


def diff(row):
    return [abs(x-y) for x,y in zip(row,row[1:])]


def pascal(a):
    y = list(a)
    step = 1
    while step < len(y):
        for j in range(step,len(y)):
            if j & step:
                y[j] ^= y[j-step]
        step *= 2
    return y


def admissible(w,k,s):
    u = len(w)-1-s
    return (all(any(w[t:t+u]) for t in range(k,s+1))
            and w[k-1:k-1+u] not in ([1]+[0]*(u-1), [0]*(u-1)+[1]))


def base(w,k,s):
    assert admissible(w,k,s)
    u = len(w)-1-s
    b = pascal(w[k-1:])
    a = b[:u]
    if any(a):
        a[-1] += 2
        if a[-1] == 3 and not a[-2]:
            a[-2] = 2
    return a + [4-3*x for x in b[u:]]


def lift(w,k,s):
    a = base(w,k,s)
    for t in reversed(range(k-1)):
        b = [w[t]]
        for x in a:
            b.append(b[-1]-x if b[-1] > x else b[-1]+x)
        a = b
    return a


def test_small():
    good = bad = 0
    for n in range(3,12):
        for mid in product((0,1),repeat=n-1):
            w = [1,*mid,0]
            s = max(i for i,z in enumerate(w) if z)
            for k in range(2,s+1):
                if not admissible(w,k,s):
                    bad += 1
                    continue
                good += 1
                g = lift(w,k,s)
                assert 1 <= min(g) <= max(g) <= 2**(k+1)
                assert pascal([x%2 for x in g]) == w
                a = [g]
                for _ in range(n):
                    a.append(diff(a[-1]))
                assert [row[0] for row in a] == w[:-1]+[2]
                x = 0
                for t in range(n,k-1,-1):
                    l,r = a[t-1][x:x+2]
                    assert min(l,r) == int(t in (k,s+1))
                    x += r > l
                assert a[k-1][x] == 4
    print("constructed, excluded",good,bad)


def prime_data():
    n = 600000
    sieve = bytearray([1])*n
    for i in range(2,isqrt(n)+1):
        if sieve[i]:
            sieve[i*i::i] = bytes(len(range(i*i,n,i)))
    p = [x for x in range(3,n) if sieve[x]]
    return p, pascal(diff([x//2%2 for x in p]))


def route(a,s,u):
    def descend(word,top,bottom,x):
        if top == bottom:
            return x,0
        if top+1 == bottom:
            y = (word >> x) & 3
            assert y in (1,2)
            return x + (y == 2), int(y == 2)
        m = (top+bottom)//2
        z = word
        h = m-top
        while h:
            z ^= z >> (h & -h)
            h &= h-1
        y, right = descend(z,m,bottom,x)
        i, left = descend(word,top,m,y)
        return i,left+(right << (m-top))

    bits = int(''.join(str(x%2) for x in reversed(a)),2)
    x, dirs = descend(bits ^ (bits>>1),3,s,u)
    assert sorted(a[x:x+2]) == [1,4]
    return x+(a[x+1]==4), ((dirs^(dirs>>1))&((1<<max(0,s-4))-1)).bit_count()


def unit_lift(a,i,cap):
    parents = []
    states = {(1,1)}
    for j,h in enumerate(a):
        nxt = {}
        for x,y in sorted(states):
            for d in (abs(x-y)+h,abs(x-y)-h):
                if d < 0:
                    continue
                for z in (y+d,y-d):
                    if not 1 <= z <= cap:
                        continue
                    if j == i:
                        if min(d,abs(x-y)) != 1:
                            continue
                        if (min(x,y) if abs(x-y) > d else min(y,z)) != 1:
                            continue
                    nxt[y,z] = x
        if not nxt:
            return None
        states = nxt
        parents.append(nxt)
    y,z = min(states)
    g = [z,y]
    for step in reversed(parents):
        g.append(step[g[-1],g[-2]])
    g.reverse()
    assert diff(diff(g)) == a
    return g


def prime_examples():
    p,wall = prime_data()
    record = s = 0
    for n,z in enumerate(wall[:46793]):
        if z:
            s = n
        if n-s <= record:
            continue
        record = n-s
        if record < 2:
            continue
        w = wall[:n+1]
        a = base(w,3,s)
        i,t = route(a,s,record)
        g = lift(w,3,s)
        for m in (6,8,10,16):
            v = unit_lift(a,i,m)
            if v is not None:
                g = v
                break
        b,c,d = g[i:i+3]
        assert [j%2 for j in g] == diff([x//2%2 for x in p[:n+2]])
        assert abs(abs(b-c)-abs(c-d)) == 4
        print(n,record,i,t,max(g),g[i:i+3],p[n+1])


if __name__ == "__main__":
    test_small()
    prime_examples()

