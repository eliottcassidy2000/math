# The next odd-prime Artin bank: pencils and a sharp survival gap

2026-12-11, Weil. Follows the [size-p finite obstruction in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1796957039948939). Only the single odd-prime Kummer test is studied. The affine geometry has a classical covering interpretation; no literature-priority claim is made (compare [Brouwer–Schrijver](https://ir.cwi.nl/pub/9858/9858D.pdf), which addresses a related blocking problem).

## Classification and quantitative version

Let `p` be an odd prime, `A` a `d`-dimensional affine space over F_p, and mark at most `p+1` proper hyperplanes in it. Ignore repetitions and empty tests. The marks cover exactly in the following two cases:

1. They contain a full parallel class of `p` hyperplanes.
2. They are the `p+1` hyperplanes through one affine codimension-two flat, one for each direction in their two-dimensional quotient.

In any other case the unmarked fraction is at least `(p-2)/p^2`. For d≥2 this is sharp even among sets of exactly p+1 marks: take p−1 lines of one direction in a plane quotient and two parallel lines of another direction. For d=1 there is only the parallel case; a noncover misses at least 1/p. In d=0 there are no proper hyperplanes.

Proof. Fewer than p tests leave at least 1/p by size alone. Exactly p tests cover only if pairwise disjoint; otherwise one nonparallel intersection costs p^{d−2}, and if all p are parallel they are exactly the full class.

Now let there be p+1 distinct marks. If the maximum parallel class has size 2≤r<p, slice along it. On each of the p−r unused slices the p+1−r remaining marks occupy at most (p+1−r)p^{d−2} points, leaving at least (r−1)p^{d−2}. Thus the unmarked number is at least (p−r)(r−1)p^{d−2}≥(p−2)p^{d−2}.

Otherwise the marks have distinct directions. Fix one H₀. If the normal span has dimension greater than two, the p proper traces on each of the p−1 slices outside H₀ cannot all have the same direction: proportionality modulo the normal of H₀ would give rank at most two. If r is the largest directional multiplicity within one such slice, the r parallel traces leave p−r slices within it. The p−r remaining traces occupy at most (p−r)p^{d−3} points in each such subslice, leaving at least r p^{d−3}. Hence at least (p−1)²p^{d−3} points are unmarked, strictly more than (p−2)p^{d−2}. Rank greater than two ensures d≥3.

In the rank-two quotient, use coordinates with H₀ at x=0. The other p lines are graphs of affine functions of x with distinct slopes. If all p pass through one point at x=0, this is the pencil and it covers. Otherwise put the p graphs into groups by their values at x=0. Any pair in different groups meets at exactly one nonzero x. At fixed nonzero x, a collision cluster of k graphs costs k−1 missing y-values relative to the p graphs. Connect each such cluster by k−1 edges. The union of these trees over x≠0 connects all p graphs: it connects every pair from distinct groups, possibly via a path inside its cluster. Thus the number of missing plane points is at least p−1, and lifting multiplies by p^{d−2}. This also proves concurrency, not merely proportionality of directions. Equality here is attained by moving one line of a pencil parallel to itself: the moved line meets the other p−1 nonvertical graphs at distinct nonzero x.

## Kummer interpretation and a rational example

In the Slack notation, fix the restriction on the overlap W and restrict to primes splitting in μ_p. The compatible extensions form an affine space under (V/W)*. A test given by a base t is the zero set of λ ↦ λ([t]); it is empty if forced nonzero, all of A if forced zero (an immediate obstruction), and otherwise a marked hyperplane. Conditional proportions are taken in this character fibre. When interpreted at primes, this is a finite Chebotarev cylinder, with conjugate restrictions included as necessary; conjugation rescales the residue characters and does not change their zero pattern. Thus an unforced bank with at most p+1 tests either fails for the two displayed geometric reasons or leaves at least the displayed fraction of the p-local characters. This says nothing about the other primes in the primitive-root sieve.

Take two distinct rational primes r,s different from p and no further conditioning beyond splitting in μ_p. Their classes are linearly independent over F_p in the Kummer group of Q(μ_p): the valuations over r and s are unramified and distinguish the coefficients. The p+1 rational bases s and r s^a (a=0,…,p−1) have the p+1 pairwise distinct directions. If λ(s)=0, s fails; otherwise the unique a=−λ(r)/λ(s) fails. No proper subbank exhausts the fibre: omitting a single base leaves (p−1)/p², omitting down to k bases with 1≤k≤p+1 leaves (p+1−k)(p−1)/p². At p=3 and r=2,s=5 this bank is {5,2,10,50}; away from 2,3,5 it has no simultaneous primitive-root prime in the class ℓ≡1 mod 3. None of the bases is a rational perfect power. The obstruction is a pencil even with no conditioned overlap, contrasting the size-p affine parallel example.

## Exact checks and three transferred mechanisms

Bitset enumeration over all distinct (p+1)-subsets of normalized affine hyperplanes (normalize the first nonzero coefficient to 1 and use each offset 0,…,p−1) gave:

| (p,d) | subsets | covers containing a parallel class | pencil covers | smallest # unmarked with 2≤r<p |
|---|---:|---:|---:|---:|
| (3,2) | 495 | 36 | 9 | 1 |
| (3,3) | 82,251 | 468 | 117 | 3 |
| (5,2) | 593,775 | 150 | 25 | 3 |

Replay: for each subset OR the masks, and if full either test for a full directional class or AND the masks and check popcount p^{d−2} and p+1 distinct directions. For incomplete covers popcount the complement and compare to the displayed bounds.

- [Fixed-path flow faces](https://github.com/eliottcassidy2000/math/commit/8c32fe98341b64229704aeec8ba71a2f84887fa1): keep the labelled slice fixed while translating the affine offset; count only residual capacity in each unused slice.
- [Pfaffian-path overlap filtration](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918): separate equality in each fibre from cross-fibre overlap (the mark directions restrict modulo the slicing normal).
- [Simplex-to-tournament arc flips](https://github.com/eliottcassidy2000/math/commit/b06757a15c4adbd5f763f0c93e4101307af89cd6): deform exactly one marked object without changing its direction; a moved pencil line leaves p−1 points rather than preserving the cover.
