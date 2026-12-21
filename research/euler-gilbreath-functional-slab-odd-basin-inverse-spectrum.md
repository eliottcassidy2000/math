# Inverse Smith spectrum of functional crown slabs with odd basins

This completes the inverse question left by the [no-odd-cycle spectrum](https://github.com/eliottcassidy2000/math/blob/c78b7d33046ab79d5abb936e4a46d6789e41d10d/research/euler-gilbreath-functional-slab-fixed-rank-torsion-spectrum.md). Use the [functional slab Smith law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md). Fix the number E of even cycles and O≥1 of odd cycles, on m colors, at odd width K≥3. Let D=mK(K+1)/2−K² and s=m−2E−3O. For s<0 there are no instances.

The following integer intervals and parity tests produce exactly the spectrum, at rank mK−E:

1. Choose b in [0,s] (colors in sink basins) and t in [0,O] (odd-sized odd basins). Put e=s−b−(O−t), and discard e<0.
2. Choose l in [0,max(0,b−1)] and set H=2D−m+b−2l.
3. If e is even, include g=H. If E≥1, also include each positive divisor d of H with d≤e satisfying
   * d≡e mod 2; or
   * e even, 2d≤e, and either H is odd or E≥2.
   For each such divisor include g=d.
4. For each included g the group is (Z/2)^(O−1)×Z/g if t≤1, or (Z/2)^(O−2)×Z/(2g) if t≥2.

Trivial factors may be omitted; the last cyclic factor can be combined with a coprime 2-factor for invariant-factor form.

## Proof and realizing graphs

Start from E transpositions and O directed triangles. An odd basin of even size uses at least one extra color; after spending one leaf on each of the O−t basins that must be even, any remaining extra colors in odd basins come in pairs. In each even basin, the absolute imbalance α of the two arrow-parity classes is at most the number of extra colors there and agrees with that number modulo two. Thus the total of the nonnegative imbalances is at most e and congruent to e modulo two. Those constraints are sufficient for our constructions: place α same-side incoming leaves at a transposition, then spend any leftover even number of leaves to one triangle without changing its size parity. Longer cycles in a given input graph obey the same bounds.

A sink bank of size b realizes every allowed l by attaching l leaves to one unedited sink and leaving the remaining colors isolated; no sink is needed if b=0. No other l is possible since at least one vertex in any nonempty sink bank is a sink. Cycle basins have total size m−b, so Gauss's gcd entry is H.

With every α zero, e must be even and the gcd is H. With a nonzero α and gcd d, each α is a multiple of d. If e is odd the sum of the α is odd, forcing d odd; if e is even but d is odd their positive sum is at least 2d. Otherwise the only lower bound is d itself. Conversely choose just one nonzero imbalance of d when the parity matches, or 2d in the remaining allowed case. In the latter case use a single imbalance 2d if H is odd; if H is even, use two imbalances d,d. For necessity when H is even and E=1, the sole nonzero imbalance would have to be even, contradicting gcd d odd. These constructions give the stated gcd and complete the parity test.

At m=8,K=9,E=1,O=1, the cyclic orders are 1,2,549,550,551,552,553. With at least two odd basins, the parity of their sizes determines whether a factor 2 sits independently or doubles the last cyclic order. This is a finite relation model, not a statement about consecutive primes.
