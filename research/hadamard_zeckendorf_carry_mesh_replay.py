"""Integer fixed-point enclosures for the carry mesh and growing sieve."""
from math import isqrt

P = 1 << 300
A = (isqrt(5 * P * P) - P) // 2
# A/P < alpha < (A+1)/P.
def scaled(form):
    c, d = form
    return c * A + d * P

def cmp_bound(form):
    c, d = form
    z = scaled(form)
    return z - abs(c), z + abs(c)

def mesh(k):
    L = 1 << k
    # Each pair (c,d) stands for (c*alpha + d)/L.
    endpoints = [(L, -L), (L, 0)]
    cuts = endpoints[:]
    for j in range(1, k+1):
        m = 1 << j
        for s in range(-m, m+1):
            pair = (L//m, -s*(L//m))
            if scaled(endpoints[0]) < scaled(pair) < scaled(endpoints[1]):
                cuts.append(pair)
    cuts.sort(key=scaled)
    assert len(cuts) == (1 << (k+1))
    def sub(v, w):
        return (v[0]-w[0], v[1]-w[1])
    gaps = [sub(v,w) for w,v in zip(cuts,cuts[1:])]
    assert all(cmp_bound(g)[0] > 0 for g in gaps)
    options = []
    for d in range(1,k+1):
        n = (1 << d)-1
        z = (n*A+P//2)//P
        f = n,-z
        assert abs(scaled(f))+n < P//2
        options.append(f if scaled(f)>0 else (-n,z))
    actual = min(gaps,key=scaled)
    want = min(options,key=scaled)
    assert actual == want
    return cuts, actual

def B(u):
    return (isqrt(5*(u+1)**2)-(u+1))//2

def word(u,k):
    base = B(u)
    return tuple(B(u << j) - (base << j) for j in range(1,k+1))

checks = 0
for k in range(1,10):
    cuts, gap = mesh(k)
    if k > 6:
        continue
    for M in range(1,33):
        for r in range(1,M+1):
            want = len(cuts)-1
            seen = set()
            for t in range(27*M*(4**k)+1):
                seen.add(word(r+M*t,k))
                if len(seen)==want:
                    break
            assert len(seen)==want
            checks += 1
assert checks == 3168

best = P
records = []
for d in range(1,129):
    n = (1<<d)-1
    z = (n*A+P//2)//P
    v = abs(n*A-z*P)
    assert v+n < P//2
    if v < best:
        assert v+n < best
        best = v
        records.append(d)
    else:
        assert v-n > best
assert records == [1,2,6,20,46,101]
print(checks, records)
