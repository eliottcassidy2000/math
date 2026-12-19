# Two arithmetically admissible futures of the double-zero prime fold

[Euler's two-sided fold](https://github.com/eliottcassidy2000/math/blob/b1b707f3856a535bacbadadff9f0bfb6486c18b1/research/euler-gilbreath-double-zero-payment-independent-folds.md) gives left half-gaps {2,8} and right half-gaps {1,3,9} around the seven-prime pattern A=(0,2,12,14,18,20,24). The fixed sample at 18,540,463 only takes (8,9). Now drop the fixed sample and keep the named old seven-prime pattern. Does the same fold select (8,9) on *every* prime translate?

## Exact shape obstruction and conditional realization

Four of the six branches cover all five residue classes, so none can occur as a prime block above 5. This leaves **both** (8,3) and (8,9). At moduli 3,5,7 both force the *same* starting residues for A, namely 2,4,6. In each case all other primes up to the tuple size automatically admit a translation (2 is the parity condition); larger primes admit one because there are nine offsets. The two exact consecutive-prime templates would have, respectively, **seven** and **eleven** holes on the wheel of 3, with identical height 3 and zero toll for both steps.

Under Dickson's conjecture **each template occurs consecutively infinitely often**. To see why imposing consecutiveness causes no added obstruction, already enforce the admissible anchor residues at 3,5,7. Assign every interior missing odd site not already forced composite a different auxiliary prime larger than the full span, and set the anchor so that prime divides its assigned site. CRT makes these restrictions simultaneous. None of these auxiliary primes can divide a desired offset, since the two offsets differ by less than the new modulus. At remaining primes, reducing the anchor progression still leaves exactly the underlying admissible tuple test. Dickson applies to the nine affine forms, and at large anchors their excluded interior sites are strictly larger than their assigned divisors.

More precisely the full Hardy–Littlewood prime tuple asymptotic for the two nine-term families and their ten-term enlargements gives a **75:98** asymptotic ratio of consecutive realizations, short to long. An unwanted interior prime contributes at most one order down in the logarithm: if admissible use the ten-tuple asymptotic, otherwise there are only finitely many exceptions. The quotient of singular series has just three nontrivial factors:
```
p       11     23     29
nu_short 8      8      9
nu_long  7      9      8
ratio   3/4   15/14  20/21 = 75/98
```
Both shapes have the same residue counts at every other prime up to 58. Beyond 58 no offsets collide at all. Neither conditional statement proves this ratio for actual primes.

## The next checked fold barrier

An unpaid fold extends on either end by an outer half-gap y. On the opposite-end-deleted sibling, follow that newly added edge. If the exposed old edge heights in consecutive rows are e_i, the one-dimensional transfer is y -> |y-e_0| -> ||y-e_0|-e_1| -> ... . A final zero requires y at most sum(e_i). This is a finite exhaustive bank, with no prime-gap bound assumed. At each node reject a translated shape iff it fills residues modulo some prime; only primes at most the number of sites need checking. Deduplicate the named offset tuples, not the construction routes. The table lists all such admissible descendants of the two original extensions:

| Additional unpaid steps | Short count | Minimum span | Long count | Minimum span |
|---:|---:|---:|---:|---:|
| 0 | 1 | 46 | 1 | 58 |
| 1 | 3 | 60 | 5 | 82 |
| 2 | 13 | 62 | 47 | 86 |
| 3 | 97 | 66 | 459 | 90 |
| 4 | 884 | 72 | 5997 | 96 |

For example the short minimum at four further steps is (-28,-22,-18,-16,0,2,12,14,18,20,24,30,44). It has a chain of six height-3 zero-payment extensions from A (no claim that this shape's nine or more required primes have been found). Thus finite residue admissibility does not force a payment anywhere on that six-step chain. This is also an exact boundary on the [S₆ round-trip read](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md): the same small wheel marks and the same local fold toll can lead to distinct charges and spans in the next generation.

### Short exact reproduction

```python
from math import isqrt
A=(0,2,12,14,18,20,24)
def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
def rows(a):
    g=tuple((b-c)//2 for c,b in zip(a,a[1:]))
    ans=[]
    while g:
        ans.append(g)
        g=tuple(abs(b-c) for c,b in zip(g,g[1:]))
    return ans
def admissible(a):
    return all(len({x%p for x in a})<p for p in primes(len(a)))
def extensions(a):
    old=rows(a)
    for side in [0,-1]:
        for y in range(1,1+sum(row[side] for row in old[:-1])):
            b=(a[0]-2*y,*a) if side==0 else (*a,a[-1]+2*y)
            sibling=b[:-1] if side==0 else b[1:]
            if admissible(b) and rows(sibling)[-1]==(0,):
                assert rows(b)[-1]==(3,)
                yield b
for right, want in [(30,[(3,60),(13,62),(97,66),(884,72)]),
                    (42,[(5,82),(47,86),(459,90),(5997,96)])]:
    f={(-16,*A,right)}
    for target in want:
        f={child for a in f for child in extensions(a)}
        assert (len(f),min(a[-1]-a[0] for a in f))==target
```
