# The highest-bit split maximizes start phases for each fixed cap

[Lagrange's cap average](https://github.com/eliottcassidy2000/math/blob/b167697a43effd6cd700cd793d121b24c121c32f/research/lagrange-gilbreath-top-cone-cap-density-and-start-mass.md) favors the highest-bit split on average. In fact it is **pointwise optimal at every prime for every fixed cap**, and hence simultaneously maximizes the Chinese-remainder count on every wheel and the Hardy–Littlewood singular series of every admissible top-height template.

Use the [fixed-cap top-height classification](https://github.com/eliottcassidy2000/math/blob/14bd0ddde868cd8fe62817d23cfb98e2abb2d7a9/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md): for 3|H every top-height admissible word is H^i,1,H^j, with i+j=n and i&j=0. At an odd prime p|H the number of allowed starts is p−2. Otherwise set d=H⁻¹ mod p in {1,…,p−1}, and m=max(i,j). With [x]_+=max(x,0), the number of allowed starts is
```
u_p(i,j) = [p−d−n−1]_+
         + [min(p−1−m, d−1, 2p−d−n−1)]_+ .
```
An odd prime counts starts in half-gap coordinates; converting full gaps by multiplication by 2 is invertible there. Mod 2 there is the same one allowed parity for every split.

**Proof.** Scale by H⁻¹ and translate the site immediately before the short step to zero. The forbidding offsets become the two cyclic intervals [−i,0] and [d,d+j]. If either rail has length at least p it already covers every residue, and both terms in the formula vanish. Otherwise the first interval leaves [1,p−i−1]. The second interval can remove a wrapped initial segment and its nonwrapped run. The uncovered part above d+j has [p−i−1−d−j]_+ points. The part before d has [min(p−i−1,d−1)−max(0,d+j−p)]_+ points, which expands to the second term of the formula. The displayed expression is symmetric in i,j and nonincreasing in m. By Lucas the largest binary bit B of n belongs entirely to one arm, so m≥B, and the split (B,n−B) attains equality. This argument compares prime-by-prime, without averaging H.

For an admissible template the singular-series factors are u_p/p times (1−1/p)^(−(n+2)). Only finitely many factors can differ between splits, since for p>nH+1 all offsets are distinct. Thus both the finite-wheel and singular-series dominance are exact. For H=30,n=7, both (4,3) and (2,5) are admissible; their allowable-phase counts at 7,11,13 are (2,6,8) and (1,5,7), and agree at the other primes. Their predicted prime-tuple constants have exact ratio 96/35, not an actual occurrence statement.

**Several splits must pass at the same start.** For a family of split indices i the *union* of all forbidden offsets after common scaling, now relative to the start, is [0,max i] ∪ [min i+d,n+d] modulo p. The first intervals are nested forwards and the second backwards, so checking only the two extreme splits is sufficient and exact for every prime. This quantifies a common-start requirement that individual phase counts do not determine.

**Check.** Direct residue enumeration verified the first identity on 85,328 choices of prime, nonzero cap residue, and two rail lengths for p=3,5,7,11,13,17,19,23,29,31; rail lengths each ran from 0 through p. For the worked example a separate direct product through 211 checks all exceptional primes; above 211 the factors coincide automatically.

This orders the local predictions for the H−1 extremizers. Even the largest singular series does not prove primality or consecutive-prime realization, and the coefficients here do not settle Gilbreath.
