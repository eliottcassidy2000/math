# Exactly when two marked Mondrian points are deleted next to each other

Work in the fixed [24-tile primitive affine pattern](https://github.com/eliottcassidy2000/math/blob/f6616f9bb81cbb66e5ea6cbe0d92ad6d4eacec7b/research/ramanujan-mondrian-24-sharp-affine-side-gap.md). Divide physical sides by 24 and put U=672, V=275, M=UV. Take both signed least-gap families Ua−Vb=±1. Let p be a prime not dividing M. With horizontal valuation fixed to e≥1 there are two marked residue classes of shorter side at the weaker condition p^e|a; strengthening to v_p(a)=e deletes one mark per sign per period p^(e+1)M. Use b instead for a vertical valuation. The other multiplier is automatically a unit, and there are no tile-shape walls because p does not divide the primitive tile area, whose prime support equals that of M.

**Classification at e=1:** the two deletions are adjacent in the weaker cyclic ordering precisely for **horizontal p=31,47** and **vertical p=19**. For all other primes prime to M, including every prime p≡29 mod275, the deletions are separated. This separates the [infinite nonminimum-aspect window in the 29 residue class](https://github.com/eliottcassidy2000/math/blob/e0fe994c2e682cd78c92c685772e372d12e44323/research/mondrian-prime-family-exact-nonminimum-gap-window.md) from adjacency of the eventual rounding defects: the former occurs in a class where the latter never does.

**Proof.** Write S+ and S− for the shorter normalized sides. In the horizontal case S+=Ua−1 and S−=Ua; also S+≡0 mod V and S−≡−1 mod V. Thus the directed distance h=S−−S+ between the two deleted marks satisfies h≡1 mod U p^(e+1), h≡−1 mod V. In the vertical case reverse direction and swap U,V. For (C,D)=(U,V) or (V,U), respectively, take the residue
```
h = 1 + C*p^(e+1)*j,   1 <= j < D,
C*p^(e+1)*j = −2 mod D.
```
The weaker pattern has exactly two marks per coarse period L=p^e M, alternating by sign. The two fine deletions are neighbors iff one directed arc connecting them has length less than L, i.e. min(h,pL−h)<L. No same-sign mark can intervene strictly within that short arc; if neither arc is shorter than L then both include another mark. Since j and D−j are positive, the shorter of the two distances is at least C*p^(e+1)−1. Thus p>D cannot qualify, **uniformly in e**. Testing the finite prime list at e=1 proves the classification. In a general coprime frame with both U,V>2 the same formulas and prime cutoff hold.

When deletions are adjacent, let s be their shared gap, the shorter circular distance. This consumes three gaps s,L−s,L−s and replaces them with 2L−s. The exact gap multiset in a fine period has p−1 copies of s, p−2 copies of L−s, and one 2L−s. When separated, each deletes one of each coarse gap and inserts L; compare the [prior p=29 calculation](https://github.com/eliottcassidy2000/math/blob/659f81e75d0c653e77940661b19f1e9e4d9b0ed3/research/mondrian-prime-frontier-two-deletion-rounding-law.md). Thus in normalized sides the three exceptional maxima are 7,582,849 (horizontal 31), 15,886,751 (horizontal 47), and 4,441,249 (vertical 19). Multiply by 24 for physical shorter-side loss. The support length, not the density of surviving marks, is affected.

```python
from math import gcd,isqrt
def primes(n):
    return (p for p in range(2,n+1)
            if all(p%q for q in range(2,isqrt(p)+1)))
def table(C,D,e=1):
    res=[]
    for p in primes(D):
        if gcd(p,C*D)>1: continue
        j=(-2*pow(C*p**(e+1),-1,D))%D
        L=C*D*p**e
        h=1+C*p**(e+1)*j
        s=min(h,p*L-h)
        if s<L: res.append((p,j,s,2*L-s))
    return res
assert table(672,275)==[(31,269,3874751,7582849),(47,1,1484449,15886751)]
assert table(275,672)==[(19,26,2581151,4441249)]
```

As a replay independent of the distance formula, enumerate the two positive Bézout progressions from (133,325) and (142,347) over p² steps, keeping the appropriate scale divisible by p. Modulo p²M, delete the two points whose marked scale is divisible by p², sort the remaining shorter sides, and check their circular differences. This gives the displayed maxima and multiplicities, including the wraparound adjacency case at horizontal 31. Compare the [November signed-seam archive](https://github.com/eliottcassidy2000/math/blob/083b0ce216d499beb810b77da33ff90879a949e4/05-knowledge/results/chanpak_signed_seam_bank_20261116/seam_bezout.md): the residue sign is retained before comparing order. It is not a measure-preserving reflection of area budgets.

**Higher valuation at 29.** The horizontal mark at p=29 has adjacent deletions exactly for e≡4 or 9 mod10. Indeed 29 has multiplicative order 10 modulo 275. For k=e+1 running from 1 through 10 the least j values are 171,224,131,14,266,104,51,144,261,9. Adjacency is equivalent to 29*min(j,275−j)<275; only j=266 and 9 pass. Thus the prime singled out by the budget reversal can also merge the rounding deletions, but only on those higher valuation rungs, not at valuation one.
