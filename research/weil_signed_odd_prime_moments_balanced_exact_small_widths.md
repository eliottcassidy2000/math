# Balanced signed odd-prime moments: exact widths 8, 16 and 24

For p=3,5,7 the minimum width with equally many prescribed plus and minus signs, uniformly over all first-p-moment requests satisfying P_p≡P_1 mod p, is respectively **8, 16 and 24**, even without requiring marks. A marked full-residue chart attains each bound. This sharpens the [balanced leading-width estimate](https://github.com/eliottcassidy2000/math/blob/10c1276f07a1cddac58ab5af5ca7328c177b7c7d/research/signed-odd-prime-full-residue-moment-width.md) at these primes; there is no claim of the exact general width.

## A Fermat-carry lower bound without marks

Let B be the capacity on each sign side, and suppose both sides have exactly B inputs, padding with zeros if necessary. For any odd prime p let
```
Z_p = {t mod p : ((t+1)^p − t^p − 1)/p ≡ 0 mod p}.
```
The numerator divided by p is an integral polynomial, in the [Cauchy–Liouville–Mirimanoff family](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C6022F5429C8B766461520FE9A42F0C8/S0008439500007797a.pdf/on_cauchyliouvillemirimanoff_polynomials.pdf). For the fixed compatible request
```
P_1,…,P_(p−1) ≡ 0 (mod p²),       P_p ≡ p−p² (mod p³)
```
the exact finite-precision minimum is `B=2p−|Z_p|`, with no marking requirement.

**Derivation.** Use signed moments throughout. The lower moment residues force net counts c_r divisible by p at every nonzero residue r, and equal shore sizes force the same at zero. Write c_r=p k_r, so Σk_r=0. The next seed congruence is Σ r k_r=1 mod p. For p≤B<2p there must be exactly one positive and one negative p-block, at residues u and v respectively, with u−v=1 mod p. For B<p this congruence is already impossible. Beyond the blocks, all slots come in canceled plus/minus pairs at their own residues. At most 2+(B−p) residue classes can therefore be occupied.

The [missing-residue Vandermonde test](https://github.com/eliottcassidy2000/math/blob/e91aa4a3aabb096db58f2feabbec8e07af56e8f5/research/weil_roth_odd_prime_unmarked_width_sharp_through_thirteen.md) applies to signed counts as well: multiplying a lifted column by −1 does not change its span. For clarity, the seed’s dual coordinate at a missing r is
```
1 − (Σ k_s(s−r)^p − 1)/p mod p.
```
The r-dependent term vanishes here because Σk_s=0 (it did not vanish in the unsigned case). The target dual coordinate is 1, since the normalized upper target is −1 and the lower ones are zero. Thus every missing r must satisfy (u−r)^p−(v−r)^p≡1 mod p², i.e. v−r∈Z_p. Both block residues correspond to roots 0,−1 that are already occupied. All p−|Z_p| nonroot residues must therefore be occupied by canceled pairs, forcing B≥p+(p−|Z_p|). Conversely put one pair at each nonroot and use the two blocks; this realizes the exact first-lift conditions, and each remaining correction direction is in the occupied-column span. This sufficiency is only for the displayed finite precision, not a singular all-depth lift.

At p=3 and p=5 these polynomials have exactly the roots 0 and −1 (direct evaluation), so B≥4 and B≥8 even unmarked. At p=7 there is a stronger lower bound: pin every nonzero net count to 3 mod 7. At least four positive net residues force 12 positive inputs; otherwise at least three negative net residues force 12 negative inputs. More generally pinning every nonzero class to m=(p−1)/2 gives B≥m(m+1) for any odd p, with or without marks, by exactly this argument.

## Exact upper bounds by a signed seed replay

For a fixed lower tag take representatives α_r∈[0,p−1] of all nonzero net counts, r=1,…,p−1. At residue r each possible net count is c=α_r+p j in [−B,B]. Its minimum positive/negative budget is (max(c,0),max(−c,0)) if c≠0, and (1,1) if c=0 to keep a residue mark. It contributes j r modulo p to the top correction after subtracting the canonical α seed. Extra canceled pairs never improve the chart. The zero mark uses one remaining slot on either side.

For each pinned α vector, propagate states (used positive, used negative, top correction mod p), starting at (0,0,0). Add a local option on each residue if neither budget exceeds B. After the last nonzero residue, discard (B,B,*) because it has no room for the zero mark. The reachable top residues decide the marked chart exactly.

| p | lower label count | B with all labels | incomplete labels at B−1 |
|---:|---:|---:|---:|
| 3 | 9 | 4 | 1 |
| 5 | 625 | 8 | 1 |
| 7 | 117,649 | 12 | 2,173 |

This is a finite certificate for all seed labels. The signed marked Vandermonde lift in the original chart then proves sufficiency to every precision. For p=11 and 13, separate 5,000-label stress tests found no failure at B=30 and 42 respectively, but they are **not** exhaustive or a theorem at those primes.

## What can already be priced uniformly without the top bit?

For p≥5 the exact balanced per-shore capacity to fit **all lower count labels** with a zero mark and all nonzero residues occupied, *ignoring the last seed correction*, is B=m(m+1). The preceding unmarked lower bound applies. For the upper bound, let c be the number of zero-pinned nonzero classes and occupy each with one canceled pair. Sort the remaining s=p−1−c tags increasingly. Choose the largest k such that the first k tags cost at most B−c on the positive shore; use negative representatives for the rest. If the negative shore exceeds B−c, let a be the first unselected tag. Then both (k+1)a>B−c and (s−k)(p−a)>B−c. This would force
```
B−c < p(k+1)(s−k)/(s+1).
```
For c=0 the right side is at most m(m+1) by integrality and k+1+s−k=p. For c≥1 it is at most p(p−c)/4 ≤ B−c when p≥5, a contradiction. If both shore budgets were saturated, the two loads on the active classes would be equal, hence the total tag sum would be p(s−k); by choosing the k cheapest tags the positive cost would then be at most p k(s−k)/s≤p s/4. Together with the c pairs this is strictly less than B, also a contradiction. The s=0 case uses just the pairs and at least one spare slot. There is therefore room for a zero mark. The remaining open universal issue is the *top-bit allocation*, not the cost of the lower label or the lifting derivative.

This is a local control result, distinct from the [dyadic signed width](https://github.com/eliottcassidy2000/math/blob/57cc0f461f0ad2f49163d581138fee5bb6904bff/research/roth-signed-four-exact-moments-sharp-nineteen.md) and the actual Roth packet permission to use positive and negative inputs. The [unsigned missing-residue obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/6f92d7a9a36162aa7df92c081216ab35b479ea4f/abstract-concepts/unmarked-odd-moment-occupancy-cylinders.md) supplies the dual test, not the signed budgets.
