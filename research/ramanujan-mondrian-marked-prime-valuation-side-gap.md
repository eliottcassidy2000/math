# Exact Mondrian side gaps with prescribed prime valuations

The [primitive affine gap sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/a42d1cfb310cb26c7f6f70b295ed94ab19e4763d/abstract-concepts/axis-gcd-gap-and-reciprocal-collision-sieve.md) removes a finite set of rotated-collision slopes. Marking exact valuations on both axis multipliers adds a separate local constraint. The distinction mirrors the [exact critical-layer ladder law](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md): discarding the last valuation can change the first attainable layer. Here the model is a fixed affine template, not random ladders.

Let W=gU and H=gV, with g=gcd(W,H), for a primitive integer template with pairwise distinct oriented widths and constant tile area A. Prescribe v_p(a)=alpha_p and v_p(b)=beta_p for finitely many primes p in P; other primes are unrestricted. Let s_p=v_p(U)+alpha_p and t_p=v_p(V)+beta_p. Write the signed board gap as gd, with d nonzero.

**Exact criterion.** If s_p and t_p differ, require v_p(d)=min(s_p,t_p). If they tie at e, require v_p(d)>=e, except p=2 requires v_2(d)>=e+1. These are sufficient, even when nonsquare tiles and no rotated duplicates are required; every nonzero permitted d has infinitely many valid positive realizations. The smallest positive |d| is the product of the prescribed minimum prime powers, including the extra factor 2 at a marked dyadic tie. In particular, gap g survives iff every minimum is zero and there is no marked dyadic tie.

**Proof and exact density.** Strip off prescribed factors via a=L_a x, b=L_b y, with x,y units at every p in P. Divide U L_a x−V L_b y=d by the gcd G of its coefficients. G=product over P of p^min(s_p,t_p), since U,V are coprime and all scaling factors are supported on P. For integer d/G, the solutions of the reduced equation are one progression (x,y)=(x0,y0)+n(V',U'), with coprime positive coefficients U',V'. Modulo each p, if one coefficient vanishes and d/G is a unit, there are p−1 permissible residues of n, and if d/G vanishes there are none. If neither coefficient vanishes, the two zero-coordinate forbidden residues coincide exactly when d/G vanishes. Thus there are p−1 allowed residues if it vanishes, p−2 otherwise. CRT multiplies these counts modulo the product of P. The statement at 2 follows from p−2=0. Positive solutions occur arbitrarily far along every permitted progression. On a nonzero gap line, a/b is injective: equal slope would make two points scalar multiples, and their nonzero signed gaps would force the scalar to be one. Each square or rotated coincidence a*w_i*w_j=b*A therefore removes at most one point, even after CRT. The residue fraction is also the exact asymptotic density along the reduced Bézout progression.

**24-tile check.** The [upstream tile pattern](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/search/Minimum.md) gives primitive dimensions 16128×6600, so g=24 and (U,V)=(672,275). Prescribing a odd and v_2(b)=5 ties the valuations of the two side terms at five. Their difference has valuation at least six, so the minimum positive board gap is 24×64=1536. It is attained by (a,b)=(13,32), giving 209664×211200. If additionally v_3(a)=0 and v_3(b)=1, the gap is multiplied by 3, not by 9: the two nonzero unit residues at 3 can differ. One witness is (511,1248), with board 8241408×8236800. Both witnesses passed the full unordered shape test.

```python
from itertools import combinations_with_replacement
w = [768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
     4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
A = 4435200
for a,b,d in [(13,32,-64),(511,1248,192)]:
    assert a%2 == 1 and b%64 == 32 and 672*a-275*b == d
    if d==192:
        assert a%3 and b%9 in (3,6)
    assert all(a*x*y != b*A for x,y in combinations_with_replacement(w,2))
```

The [November signed-seam archive](https://github.com/eliottcassidy2000/math/blob/083b0ce216d499beb810b77da33ff90879a949e4/05-knowledge/results/chanpak_signed_seam_bank_20261116/seam_bezout.md) separates the retained carry from the quotient seam. Here the equal-valuation stratum is the analogue of that retained mark: it is precisely where cancellation can alter the inferred height. This comparison does not transfer Chan–Pak counts or produce a new Mondrian pattern.
