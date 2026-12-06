# Five-factor follow-up: the diagonal 29 pin is above classical rank

In [the pinned-line note](PINNED.md) the joint norm curve has genus five and an isogeny decomposition of its Jacobian into five elliptic factors. For the diagonal (1,25,49) pin, rescale the three thresholds to (25,26,74). The three pair-elliptic models y²=x(x+u)(x+v) reduce by square scalings to

    (u,v)=(1,2601),(2401,9801),(144,625),

with **exact ranks 1,2,1** respectively. Together with the rank-two product curve, this proves **rank J(Q)≥6** for the genus-five diagonal norm curve, regardless of the companion rank. The ordinary rank-below-genus Chabauty–Coleman condition cannot hold for this Jacobian. This does not rule out quotient-aware Chabauty, a cover/elliptic Chabauty argument, or a coupled Mordell–Weil sieve. In the axis case, the (1,25) and (25,49) pair factors both have rank zero; here we do not determine the complete Jacobian rank. Neither conclusion decides the nondegenerate rational points.

## Replay: two-isogeny descent without a rank database

As in the pinned-line note, test signed squarefree divisors d of B by the quartic, using U or V a unit. When A and d are both negative (and B>0) the quartic is negative for every nonzero (U,V), so remove them first. The following Python code verifies the complete surviving upper image and actual generation by rational points. The two partner entries together give the rank by dividing the product of their image sizes by four and taking the logarithm to base two.

```python
def primes(n):
    p, r = 2, []
    while p*p <= n:
        if n % p == 0:
            r.append(p)
            while n % p == 0:
                n //= p
        p += 1
    return r + ([n] if n > 1 else [])

def squarefree(n):
    out = -1 if n < 0 else 1
    n = abs(n)
    for p in primes(n):
        v = 0
        while n % p == 0:
            n //= p
            v ^= 1
        if v:
            out *= p
    return out

def check(a,b,mods,expect,points):
    ds=[1]
    for p in primes(b):
        ds += [p*z for z in ds]
    if a >= 0:
        ds += [-z for z in ds]
    for m in mods:
        q={x*x % m for x in range(m)}
        ds=[d for d in ds if any(
            (d*t**4+a*t*t+b//d) % m in q or
            (d+a*t*t+(b//d)*t**4) % m in q for t in range(m))]
    assert set(ds)==set(expect)
    got={1}
    for x,y in points:
        assert y*y==x*(x*x+a*x+b)
        z=squarefree(x or b)
        got |= {squarefree(z*k) for k in got}
    assert got==set(expect)

cases=[
 (313,24336,[256,25],[1,-1,39,-39],[(-169,0),(-156,156)]),
 (-626,625,[81],[1],[]),
 (1513,197136,[256,25],[1,-1,111,-111],[(-1369,0),(-444,11100)]),
 (-3026,1500625,[256,81],[1],[]),
 (2602,2601,[25],[1,-1,51,-51],[(-2601,0),(-1275,46410)]),
 (-5204,6760000,[256,81],[1,13],[(1300,46800)]),
 (12202,23532201,[25],[1,-1,11,-11,21,-21,231,-231],
                    [(-5929,284592),(-4851,242550),(-3696,170940)]),
 (-24404,54760000,[256,81],[1,37],[(148,87024)]),
 (769,90000,[256,169],[1,-1,3,-3],[(-625,0),(-588,3108)]),
 (-1538,231361,[25],[1,481],[(1924,43290)]),
]
for case in cases:
    check(*case)
print("PASS: all ten exact isogeny-descent images")
```
