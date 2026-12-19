"""Replay the marked Ferrers rank, carries, and first common sandwich."""
from math import gcd, isqrt

def rank(rows, p):
    rows = [r[:] for r in rows]
    h = 0
    for j in range(len(rows[0])):
        k = next((k for k in range(h, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[h], rows[k] = rows[k], rows[h]
        inv = pow(rows[h][j], -1, p)
        for k in range(h+1, len(rows)):
            c = rows[k][j] * inv % p
            if c:
                rows[k][j:] = [(v-c*w) % p for v,w in zip(rows[k][j:], rows[h][j:])]
        h += 1
    return h

checks = 0
for n in range(2, 87):
    m, ee = n, []
    for d in range(2, n+1):
        e = 0
        while m % d == 0:
            m //= d
            e += 1
        if e:
            ee.append(e)
    D = sorted({gcd(j, n) for j in range(1, n)})
    for a in range(1, 6):
        for b in range(1, 6):
            from math import prod
            ceil = lambda e, d: (e+d-1)//d
            wanted = prod(1+ceil(e,max(a,b)) for e in ee)
            wanted -= all(ceil(e,a)==e for e in ee) + all(ceil(e,b)==e for e in ee)
            rows = [[int(pow(i,a,n)*pow(j,b,n)%n == 0) for j in D] for i in D]
            for p in (2,3,5,7):
                assert rank(rows,p) == wanted
                checks += 1
assert checks == 8500

def B(n):
    return (isqrt(5*(n+1)**2)-n-1)//2

def word(u):
    return tuple(B(m*u)-m*B(u) for m in (2,4,8))

def prime(n):
    return n >= 2 and all(n % j for j in range(2,isqrt(n)+1))

def flanks(u):
    return tuple(m*u+s for m in (2,4,8) for s in (-1,1))

assert not any(all(map(prime,flanks(u))) for u in range(1,5))
assert len({word(105*k) for k in range(1,5001)}) == 15
hit = next(u for u in range(105,105526,105) if all(map(prime,flanks(u))))
assert hit == 105525 and word(hit) == (0,0,0)
print(checks, hit, flanks(hit))
