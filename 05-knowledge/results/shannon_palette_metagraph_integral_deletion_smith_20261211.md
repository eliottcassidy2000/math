# The integral vertex-deletion spectrum of palette metagraphs

This is the arithmetic refinement of [the normalized real deletion spectrum](https://github.com/eliottcassidy2000/math/commit/32e92cc2cd827eefd8a4f41397b8b68a2916aa5c), in the setting of [Fermat's marked add/delete metric](https://github.com/eliottcassidy2000/math/blob/c04ec6af0e5c458e10c177eec467aabb8a2ac95d/05-knowledge/results/fermat_palette_metagraph_marked_mass_fermat_frobenius_20261211.md). It measures what extra perspectives reveal integrally, rather than trying to predict the next class count from a single marked count.

Let V_m be the free abelian group on isomorphism classes of m-vertex complete boards with any finite palette and reversal involution. Include the empty board, let A_m=rank V_m and A_(-1)=0, and let D_r delete r vertices in every way, counting cards with multiplicity. Let J insert a new vertex whose arcs outward all have a fixed color (a source for ordinary tournaments). Put K_m=intersection of ker D_s for s≥1 on V_m.

## An integral Taylor basis

Counting the removed new vertices in an insertion proves
`
D_s J^r = Σ_t binom(r,t) J^(r−t) D_(s−t),
D_t D_r = binom(r+t,r) D_(r+t).
`
Operators with impossible degrees vanish. Define P=Σ_r(−1)^r J^r D_r, degree by degree. Then PJ=0 by the one-insertion identity. For D_s P=0 with s>0, collect the coefficient of J^a D_(a+s) where a=r−t. It is (−1)^a binom(a+s,a) times Σ_t(−1)^t binom(s,t). Thus P is the identity on K and maps all of V into K. Also
`
id = Σ_r J^r P D_r;
`
expansion and grouping by total deletion depth gives the binomial cancellation. Finally P D_r J^u on an element of K is the identity for r=u, and zero otherwise (when r<u, P kills the remaining new insertions). Therefore
`
V_m = direct sum over k=0,...,m of J^(m−k) K_k,
rank K_k = A_k−A_(k−1).
`
The splitting is integral, with no averaging or division, and the returned coordinates are explicitly P D_r. It also identifies K_k with the quotient V_k/JV_(k−1).

In this basis D_r scales the k-summand by binom(m−k,r) and sends it to the corresponding summand in degree m−r, or to zero if impossible. This gives all prime-by-prime Smith data, not merely the real singular spectrum. For a stacked bank S of deletion depths, a unimodular Euclidean change of output coordinates replaces the scale at each k by
`
gcd { binom(m−k,r): r in S },
`
with gcd zero if every scale is zero. The directions in K_m are invisible to all positive deletions; recovery refers to the entire saturated rational quotient, not recovery of an individual board from its set of cards.

## The shortest bank of card sizes

For a visible layer put j=m−k>0. When j=ℓ^a is a prime power, exactly depth j has a nonzero coefficient mod ℓ among positive depths at most j. This is the binomial coefficient rule mod ℓ (expand (1+X)^j using its base-ℓ digits). Look at the same digit rule in reverse: for every ℓ, some ℓ-power corresponding to a nonzero digit of j suffices. Depth 1 is forced if j=1, and when only j=m is present, a prime-power m is forced at its own prime.

In ordinary tournaments A_k−A_(k−1)>0 exactly for k=0 or k≥3: a sourceless board exists by taking a leading three-cycle and following it with transitive sinks. For the skew palette with ≥3 colors over a prime field, use neutral-zero insertion instead: the positive differences occur for k=0 or k≥2, since a spanning nonzero path prevents an isolated zero star. Thus j runs through 1,...,m−3 (binary) or 1,...,m−2 (skew), plus m. For m≥6 the interval contains every proper prime-power digit needed at j=m: any nonzero digit at ℓ^a<m has ℓ^a≤m−3, except possibly the largest such digit when m−ℓ^a≤2; in that case a lower nonzero digit is already available, since m−ℓ^a is 1 or 2. If the highest digit is at ℓ^a=m then m itself is a prime power and is forced. Smaller m follow directly from the same binomial test. Hence the unique minimal bank consists exactly of 1 and all occurring prime powers, omitting 1 when that layer is absent.

At order six the shortest binary bank is **{1,2,3}** and the ternary skew bank is **{1,2,3,4}**. In particular a fifth deletion depth need not be added to recover any direction. For single deletion 6→5, the binary ranks over Q, F₂, F₃ are 12, 9, 10 with cokernel invariant factors (2,6,6); the ternary skew ranks are 582, 545, 576 with nonunit factors thirty-one 2's, five 6's, and one 12. The respective class vectors through level five are (1,1,1,2,4,12) and (1,1,2,7,42,582), and substituting them in the block formula gives these numbers.

## Keeping a mark versus forgetting one

In binary let L add a source and R add a sink. They commute, and L−R commutes with every D_r by cancellation of the new-vertex term. Modulo LV, this operator acts as −R: the primitive basis of nonempty sourceless tournaments decomposes into chains under L−R, with initial generators having neither source nor sink. On the first nontrivial primitive generator, the three-cycle minus transitive triangle, L−R gives precisely the difference between the three-cycle with a source and the three-cycle with a sink. Those are two of the four order-four classes. Physical source-and-sink insertion alone on a fixed seed has at most t+1 possible outputs after t insertions (and one if the seed is transitive); for growing row encodings this cannot replace cross-edge information.

For unmarked switching classes of skew p-gain boards the integral source may not be well-defined. Over Z[1/p], insert an independently uniform new star, averaging over all p^m ordered gain choices; a gauge change permutes them, and restricting stars to survivors preserves the uniform distribution. The same commutation proof works away from p. If a distinguished vertex is retained by all deletions, gauge its gains to zero uniquely and identify the resulting board with the ordinary skew model on the remaining vertices. Then the full integral theorem works even at p. **Unmarked switching at p is not proved here.** These are finite arithmetic board models, not a construction of an absolute shtuka.
