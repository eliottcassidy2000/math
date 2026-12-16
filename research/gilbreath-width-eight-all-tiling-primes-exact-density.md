# Exact density of all width-eight multiplicative tiling primes

The [two-shape criterion](https://github.com/eliottcassidy2000/math/blob/9b102b423b712675bef63a1335f8d0162dc15def/research/gilbreath-width-eight-two-dyadic-tiling-shapes.md) can be summed over the whole dyadic Kummer tower. The densities are
```
early shape: 1/465
late shape:  1/9920
all tiling:  67/29760.
```
The eighth-power transversal chart is just the r=1 part of the first line, density 1/512. These are densities of finite multiplicative wheel tilings, not of prime sequences following the gap tape.

## The exact-frobenius distribution at each level

Write h=v₂(p−1)≥3 and let (a,b,c,d) be the logs of 2,3,5,7 in the dyadic quotient modulo 2^h. Conditional on exact h, the Galois counting measure relevant to these invariant tests is uniform on a even and b,c,d arbitrary, independently. To see that the exact-h condition is independent of these coordinates, put F_h=Q(ζ_(2^h)) and adjoin the four 2^h-th radicals. The Kummer class of 2 has order 2^(h−1): it is a square, not a fourth power. More explicitly, if 2^(2^(h−2)) were a 2^h-th power, dividing a fourth root of 2 times a root of unity by a suitable root of unity in F_h would put 2^(1/4) in an abelian extension; Q(2^(1/4))/Q is not Galois. Odd primes 3,5,7 generate independent classes of full order by valuations. The same degrees hold after replacing the base by F_(h+1), so the radical extension over F_h is disjoint from F_(h+1) over F_h. The nontrivial cyclotomic lift imposing exact h is therefore independent of the four symbol coordinates. [Chebotarev](https://pmihes.centre-mersenne.org/articles/10.1007/BF02698692/) counts these choices: the conditions are invariant under conjugation, which uniformly multiplies logs by an odd unit. The exact-h stratum has density 2^(−h).

## Early shape

Put r=v₂(a), H=2^r, and require 1≤r≤h−2. Conditional on h, the probability of valuation r is 2^(−r). For the early shape b mod H is nonzero (probability (H−1)/H), and c,d both have that same residue (probability H^(−2)). In the four lifts mod 4H, b and b+a already occupy two distinct buckets, and c,d must use the other two in either order (probability 1/8). Thus the conditional probability given r is (H−1)/(8H³). Summing exact h≥r+2 gives density
```
sum_{r≥1} (2^r−1)/(16·2^(5r))
 = (1/16)(1/15−1/31)=1/465.
```

## Late shape

The common residue mod H is now zero, so the initial matching of the four b,b+a,c,d entries with 0,a,2a,3a costs 1/(8H³). Call i the index 0≤i≤3 matched by b modulo 4H. If i=3, passage to b+a wraps the named four-term power list: the two normalized differences after dividing by 4H differ by a/H, which is odd. Their valuations cannot agree. If i=0,1,2, the two differences are identical. Thus exactly 3/4 of the matchings are eligible, and there are three independent normalized differences, for b,c,d. To have exact new valuation ℓ in each has probability 2^(−3(ℓ+1)); it requires h≥r+3+ℓ. Summing over h gives the contribution 3·2^(−5r−4ℓ)/1024 for each r≥1, ℓ≥0, hence
```
late density = (3/1024)(1/31)(16/15)=1/9920.
```
The early and late shapes are disjoint. The tail can be discarded rigorously before summing: primes with h≥B all lie in 1 mod 2^B and have density 2^(1−B). Therefore the geometric sums give natural densities, not just a formal Haar prediction.

This also gives the complete law of split levels: for early shape the first split is ν₂(b)+1 and the others r+1,r+2; for late shape the three are r+1,r+2,r+ℓ+3. The distinction is a literal wrap effect on the 1,2,4,8 block, not an extra independent phase.
