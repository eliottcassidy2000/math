# Four-step simultaneous nonvanishing for the actual skew clocks

The general [distance-coloring bounds](https://github.com/eliottcassidy2000/math/blob/16f6d12cebefa67ed554f02685a8e1d6e50e0e53/research/chan-pak-tribonacci-simultaneous-nonzero-windows.md) and [five-slot refinement](https://github.com/eliottcassidy2000/math/blob/e7f18cfffd75bec818080a9f6d9bce963e94cf8a/research/weil-chan-pak-tribonacci-five-slot-zero-stencil.md) allow arbitrary clock seeds. For the actual normalized II, IP and PP clocks, inserting the three seed vectors before the interval calculation yields a stronger theorem:

* For **every irreducible prime p>5**, every block of **four** consecutive phases contains one where all three reads are nonzero modulo p. There is no maximal-order assumption, and the theorem does not require distinct cosets.
* At p=5, **five** steps suffice and four do not. The four bad times are phases 18 through 21 after the s=2 seed, with vanishing clocks II, PP, II, IP. The bound four for p>5 cannot be lowered uniformly: at p=23 phases 302 through 304 after the seed have vanishing clocks IP, II, II.
* Without assuming irreducibility, the four-step theorem holds outside `{2,3,5,11,61,13339,14087}`. The five-step theorem holds outside the same set with 5 removed.

## Integer rank certificate

Use [the companion seed coordinates](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md). The triple (a,b,c) represents a+(c-b)theta+b theta^2, and multiplication by theta sends it to F(a,b,c)=(b,c,a+b+c). If an unknown common phase multiplier has coefficients x=(x0,x1,x2) in the basis (1,theta,theta^2), the first output on a seed (a,b,c) is (a,b,c) dot x. At a genuine start time the unknown is a power of theta and hence a unit, since theta(theta^2-theta-1)=1.

A bad block of length L chooses a zero clock at each time. Its chosen time-shifted seed rows must have a nonzero common kernel modulo p. This occurs only when p divides the gcd of the 3-by-3 minors. For L=4 all 81 gcds are nonzero; their aggregate prime support is precisely {2,3,5,11,61,13339,14087}. For L=5 the 243 gcds lose 5. The cubic already has roots modulo 11, 61, 13339 and 14087, so these primes do not enter the irreducible assertion. The gcd computation does not assume any field orbit fills its projective coset. The actual bad-phase witnesses are checked with the scalar recurrence, not just with rank deficiency.

## Exact replay

```python
from itertools import product, combinations
from math import gcd

V = ((81281,95481,190337), (82467,97335,193995),
     (83673,99225,197721))
def F(v):
    a,b,c=v
    return b,c,a+b+c
R=[V]
for _ in range(4):
    R.append(tuple(map(F,R[-1])))

def det(A,B,C):
    a,b,c=A; d,e,f=B; g,h,i=C
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def support(L, allowed):
    found=set()
    for word in product(range(3),repeat=L):
        M=[R[t][color] for t,color in enumerate(word)]
        g=gcd(*(det(*rows) for rows in combinations(M,3)))
        assert g>0
        for p in allowed:
            if g%p==0: found.add(p)
            while g%p==0: g//=p
        assert g==1
    return found

bad={2,3,5,11,61,13339,14087}
assert support(4,bad)==bad
assert support(5,bad-{5})==bad-{5}
for p in (11,61,13339,14087):
    assert any((x*x*x-x*x-x-1)%p==0 for x in range(p))

def witness(p,start,word):
    rows=V
    for t in range(start+len(word)):
        if t>=start:
            assert rows[word[t-start]][0]%p==0
        rows=tuple(tuple(x%p for x in F(v)) for v in rows)
witness(5,18,(0,2,0,1))
witness(23,302,(1,0,0))
assert all((x*x*x-x*x-x-1)%23 for x in range(23))
```

This is a prime-local bound for a named tournament family. It does not assert simultaneous avoidance at several primes, exact prime path count attainment, or a Gilbreath prime-gap bound. The new mechanism is retaining the actual three seed rows over the integers: arbitrary rank over arbitrary local states leaves only distance information, while these rows leave a finite, exactly testable prime support.

## Strengthening: the four split primes are artifacts of admitting nonunits

In fact **four steps suffice at every prime above five**, including the four exceptional split primes. At each of those split primes, exactly 16 of the 81 length-four words have a rank loss. In every one, the rank is two and the common kernel line consists entirely of nonunits in the cubic algebra `F_p[X]/(X^3-X^2-X-1)`. Since the actual phase parameter is a power of the unit X, none is a genuine obstruction. This adds a check distinct from both rank and orbit membership.

Take the cross product of two independent rows to find a nonzero kernel vector z. Multiplication by X in the **coefficient** basis (not the companion seed-coordinate basis) is `C(a,b,c)=(c,a+c,b+c)`. The norm determinant of z is the determinant with vectors z, Cz, C^2z as columns; its vanishing is equivalent to being a nonunit, including in the split case. The exact check, using the Python definitions above, is:

```python
def cross(A,B):
    a,b,c=A; d,e,f=B
    return b*f-c*e, c*d-a*f, a*e-b*d
def C(z):
    a,b,c=z
    return c,a+c,b+c
for p in (11,61,13339,14087):
    dropped=0
    for word in product(range(3),repeat=4):
        M=[R[t][color] for t,color in enumerate(word)]
        if any(det(*rows)%p for rows in combinations(M,3)):
            continue
        dropped+=1
        z=next(z for z in (cross(A,B) for A,B in combinations(M,2))
               if any(x%p for x in z))
        assert det(z,C(z),C(C(z)))%p==0
    assert dropped==16
```

## Higher precision at the two small primes

Here is the exact maximum number of consecutive times with **at least one** zero read, on the actual joint orbit. The start is again measured from s=2.

| modulus | joint state period | maximum bad run | one start |
|---|---:|---:|---:|
| 3^4 | 351 | all | every phase |
| 3^5 | 1053 | 2 | 11 |
| 3^6 | 3159 | 1 | 11 |
| 5 | 31 | 4 | 18 |
| 5^2 | 155 | 3 | 49 |
| 5^3 | 775 | 2 | 308 |
| 5^4 | 3875 | 1 | 49 |

For 3^4 and smaller ternary moduli the PP seed is already zero, so no simultaneous avoidance is possible for these normalized reads. For all higher powers than those in the last table row of each prime, there can be no two consecutive bad times, by reduction. At 2 the three seed triples are all odd, a fixed state modulo 2. For exact cyclic replay:

```python
def period_and_bad_run(q):
    initial=tuple(tuple(x%q for x in v) for v in V)
    rows=initial
    bits=[]
    while True:
        bits.append(any(v[0]==0 for v in rows))
        rows=tuple(tuple(x%q for x in F(v)) for v in rows)
        if rows==initial: break
    if all(bits): return len(bits),None
    run=best=0
    for b in bits+bits:
        run=run+1 if b else 0
        best=max(best,run)
    return len(bits),best
assert [period_and_bad_run(q) for q in
        (81,243,729,5,25,125,625)]==[
        (351,None),(1053,2),(3159,1),(31,4),(155,3),(775,2),(3875,1)]
```
