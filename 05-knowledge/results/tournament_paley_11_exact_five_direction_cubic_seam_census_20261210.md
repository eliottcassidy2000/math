# The five-direction Paley seam at eleven has an exact cubic census

December 10, 2026. Beyond [the three-direction stripe/carry classification](tournament_prime_gram_seams_three_direction_binary_carry_classification_20261210.md), the next Paley prime has genuinely cubic seams. On the eleven-vertex Paley block there are **724,132** labeled signed Gram-preserving contacts between two equally labeled blocks. Of these **63,912** admit a simultaneous coordinate reflection, and **660,220** do not. The census is an exact reduction to a small integer moment count, with a standalone replay below.

## Binary from two moments instead of 121 conditions

For an allowed family of \(h\) directions \(x+ay\) over \(\mathbb F_p\), write \(n_a(t)\in\{0,\ldots,p\}\) for the line counts of a binary contact and \(k\) for its common row count. The Fourier decomposition gives
\[
 p I(x,y)=\sum_a n_a(x+ay)-(h-1)k.
\]
Conversely, start with proposed line counts. Require their mean to be \(k\) in every direction, and the right hand side above to be zero modulo \(p\) everywhere. The formula defines an integral \(I\) with \(pk\) total ones counted with signed multiplicity, and with the proposed line counts by orthogonality of the directions. It is binary **if and only if**
\[
 \sum_a\sum_t (n_a(t)-k)^2=p k(p-k).
\]
Indeed the centered directional functions are pairwise orthogonal on the \(p^2\)-point grid; the equality is precisely \(\sum I^2=\sum I\). Every integer \(I\) has \(I(I-1)\ge0\), so the equality enforces binary values point by point. Replacing \(e\) occurrences of residue zero by their lift \(p\) changes the variance by the single amount \(e(p^2-2pk)\), independently of **which** occurrences were chosen. This is why an aggregate moment calculation gives an exact census, not a relaxation.

For any \(h\), the modulo-\(p\) line counts have degrees at most \(h-2\): for degree \(d\ge h-1\), the \(h\) distinct powers \((x+ay)^d\) are independent by the first \(h\) binomial terms and a Vandermonde. Here \(p=11,h=5\), and the allowed slopes are \(D=\{1,3,4,5,9\}\), the order-five subgroup of \(\mathbb F_{11}^\times\). The possible line polynomials are
\[
 n_a(t)\equiv A_a t^3+B_a t^2+C_a t+d_a\pmod {11}
\]
with \(A\) in the span of \(a\), \(B\) in the span of \(a,a^2\), \(C\) in the span of \(a,a^2,a^3\), and \(\sum_a d_a=4k\bmod11\). This follows by requiring the \(j\)th slope moment of a degree-\(d\) coefficient to vanish for \(0\le j\le d\), and using \(\sum_{a\in D}a^i=0\) unless \(5\mid i\).

## Gauge reduction and results

**Cubic.** Common scaling of \(x,y\) lets us take \(A_a=a\), since cubing on \(\mathbb F_{11}^\times\) is bijective. Translation by \((u,v)\) changes \(B\) by \(3A_a(u+av)\), so it kills \(B\) uniquely. There are \(1210\) original frames for each reduced tuple; replay needs only the \(11^3\) choices for \(C\).

**Quadratic.** Normalize the first nonzero coefficient of \(B=b_1a+b_2a^2\) to \(1\) or \(2\) according to its square class, with five original choices for each normalized quadratic scaling. Translation changes \(C\) in the two independent directions \(B,aB\). Keep a representative proportional to \(a^3\) if \(b_1\ne0\) and to \(a\) otherwise. There are \(605\) original frames per reduced tuple: \(5\) choices for the top coefficient, \(121\) for the translation orbit. We do not quotient by the remaining common sign. There are just \(24\) normalized choices for \(B\) and \(11\) residual linear coefficients each.

**Affine and stripes.** If a line-count polynomial is identically zero modulo eleven then its parallel lines are either full or empty, and the whole board is a stripe. Otherwise each nonconstant affine line count has average \(k=5\) or \(6\) and variance \(p(p^2-1)/12\). The binary variance identity requires exactly three active affine directions, so Gauss's three-direction carry formula accounts for all nonstripe affine cases. Each of the ten choices of triple gives \(1210\) carries at \(k=5\), and their complements at \(k=6\).

The table shows exact counts for \(k=1,\ldots,5\). Complementation covers \(k=6,\ldots,10\), and the two constant boards have \(k=0,11\).

| \(k\) | stripes | carries | quadratic | cubic | total |
|---:|---:|---:|---:|---:|---:|
| 1 | 55 | 0 | 0 | 0 | 55 |
| 2 | 275 | 0 | 0 | 0 | 275 |
| 3 | 825 | 0 | 0 | 0 | 825 |
| 4 | 1,650 | 0 | 6,050 | 42,350 | 50,050 |
| 5 | 2,310 | 12,100 | 29,040 | 267,410 | 310,860 |

A simultaneous reflection \((x,y)\mapsto(u-x,v-y)\) must preserve each direction's line counts. Thus no cubic board or carry can admit one, since a nonzero odd leading coefficient changes sign. For a quadratic board, the reflection exists exactly when the normalized \(C\) is zero and the selected zero lifts are symmetric under \(t\mapsto-t\) in every direction. This follows by comparing linear coefficients for each nonzero \(B_a\), yielding \(C_a=-B_a(u+av)\); if \(B_a=0\), invariance instead requires \(C_a=0\), the same relation. The replay gives 10 and 40 reduced symmetric quadratic boards at \(k=4,5\), respectively. Finally there are \(5\cdot11(2^6-2)=3410\) nonconstant symmetric stripes (each nonconstant one-variable word has at most one reflection), and two constants. The symmetry total is \(2\cdot605(10+40)+3412=63912\).

For a concrete cubic case, take \(k=5\) and the following \((A,B,C,d)\) in the slope order \(1,3,4,5,9\):
\[
 (4,2,0,7),\ (1,6,7,3),\ (5,8,7,5),\ (9,10,0,4),\ (3,7,8,1).
\]
Use least nonnegative residues throughout; no zero lift is needed. The five centered squared sums are \(66,44,66,44,110\), totaling \(330=11\cdot5\cdot6\), so the contact is binary. All five Fourier directions are active.

## Exact replay

~~~python
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb

p = 11
D = (1, 3, 4, 5, 9)
Z = (0,)*5

def binom(n,k):
    return comb(n,k) if 0 <= k <= n else 0

@lru_cache(None)
def options(a,b,c,k,symmetric):
    out = []
    for d in range(p):
        vals = [(((a*t+b)*t+c)*t+d)%p for t in range(p)]
        e = k - sum(vals)//p
        z = vals.count(0)
        if not 0 <= e <= z:
            continue
        var = sum((x-k)**2 for x in vals) + e*(p*p-2*p*k)
        if var > p*k*(p-k):
            continue
        if symmetric:
            fixed = int(d==0)
            pairs = (z-fixed)//2
            ways = sum(binom(pairs,(e-f)//2) for f in range(fixed+1)
                       if (e-f)%2==0)
        else:
            ways = binom(z,e)
        if ways:
            out.append((var,d,ways))
    return out

def count(A,B,C,k,symmetric=False):
    opts = sorted((options(a,b,c,k,symmetric)
                   for a,b,c in zip(A,B,C)), key=len)
    left = Counter()
    for (x,d,w),(y,e,v) in product(*opts[:2]):
        left[x+y,(d+e)%p] += w*v
    ans = 0
    for (x,d,u),(y,e,v),(z,f,w) in product(*opts[2:]):
        ans += u*v*w*left[p*k*(p-k)-x-y-z,(4*k-d-e-f)%p]
    return ans

def linear(c1,c2,c3):
    return tuple((c1*a+c2*a*a+c3*a**3)%p for a in D)

cubic = [0]*6
quad = [0]*6
sym = [0]*6
for c in product(range(p),repeat=3):
    C = linear(*c)
    for k in range(1,6):
        cubic[k] += count(D,Z,C,k)

tops = [(w,w*z%p) for z in range(p) for w in (1,2)]+[(0,1),(0,2)]
for b1,b2 in tops:
    B = linear(b1,b2,0)
    for k in range(1,6):
        for z in range(p):
            C = linear(0,0,z) if b1 else linear(z,0,0)
            quad[k] += count(Z,B,C,k)
        sym[k] += count(Z,B,Z,k,True)

assert cubic == [0,0,0,0,35,221]
assert quad  == [0,0,0,0,10,48]
assert sym   == [0,0,0,0,10,40]
~~~
