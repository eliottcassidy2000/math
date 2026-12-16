# Exact neutral guards have full entropy per slot

Fix a moment level r. For all sufficiently large dyadic lengths L, let N_r(L) be the number of binary subsets of slots 0,…,L−1 satisfying
```
sum_(j selected) binom(j,k) = binom(L,k+1)/2  for k=0,…,r.
```
Then
```
N_r(L) >= 2^(L − O_r(sqrt(L))).
```
Thus log₂ N_r(L)/L tends to 1. This treats the **exact neutral center** rather than the near-boundary entropy in [the pinning and entropy theorem](https://github.com/eliottcassidy2000/math/blob/5e1eb0fdcc65b8b57d206b3e2ba81cd00058d532/research/newton-moment-fibers-adversarial-pinning-and-entropy.md). It complements the [24-slot wrap-guard alphabet](https://github.com/eliottcassidy2000/math/blob/d8e9ce426328962aea61b4a8d4c8f7b85a3044c6/research/gilbreath-octic-onset-24-slot-guards-large-multiplicity.md) but does not assert a better count for the specific finite seeds in that note.

## Freeze most slots, reserve only a square-root bank

Use signed words in {−1,+1}; neutrality means signed binomial moments zero. A full aligned Thue–Morse block of length B=2^(r+1) vanishes in all grades 0 through r, with either orientation. Fix a finite block-supported signed flip gadget G_k of unit leading coefficient at each grade k<=r. For grades through four there are [explicit primitive masks](https://github.com/eliottcassidy2000/math/blob/6f2df5f46b44fb8bdd07ef34c2182ca466fbfb64/research/fermat-gilbreath-octic-primitive-local-gadgets-and-explicit-width.md). For general fixed r, the [coprime sparse-switch construction](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) gives a finite unit gadget: use two product differences with coprime leading coefficients, take their fixed Bézout combination on disjoint blocks, and put each selected monomial in its own B-block to allow either local sign. Translate that proof with B in place of 32. All size constants depend only on r.

A gadget may be applied with either sign, or not at all: before flipping choose the appropriate overall orientations of its neutral blocks. Dyadic dilation t=2^s gives first nonzero coefficient t^k in grade k. Arbitrary B-aligned translation is permitted after dilation: the dilated copy of an original block starts on a B-boundary, and inside any new B-block the discarded high bits are fixed, so the Thue–Morse sign differs from the original by at most a constant. Translation does not change the leading coefficient.

Choose the top dilation scale t so all dilated gadgets fit in L/2 and t is comparable to L, with constants depending only on the fixed gadgets. For grade k>=1, pre-reserve at most 2^k−1 copies at every lower dyadic scale and K_k sqrt(L) copies at the top. For grade zero reserve K_0 sqrt(L) undilated units. **Reserve only complete B-blocks touched by selected monomials**, not the entire spans of large gadgets. Each scaled gadget touches O_r(1) blocks. There are order L legal aligned shifts for each gadget, and each occupied block rules out only O_r(1) shifts. Hence all O_r(sqrt(L)) gadgets can be placed beforehand without overlapping any reserved blocks. This is why macroscopic scales and a sparse reserve can coexist.

## Count the free words, then complete each one

Fill all unreserved sites independently with fair signs. For each k the grade-k moment has mean zero and variance at most L^(2k+1); this follows from |binom(j,k)|<=L^k. With probability at least 3/4 all r+1 moments have magnitude <=C_r L^k sqrt(L), by Chebyshev and a union bound. Each of these moments is even: the total unsigned binomial moment is even for dyadic L>=B, and removing a complete neutral block preserves that parity. Thus half of each signed residual is an integer; a physical flip contributes twice the corresponding signed monomial.

Correct grades 0,…,r in order. At grade k>=1 use greedy radix 2^k through the lower scales and repeated top digits. Any earlier gadget has O_r(1) flipped sites, each contributing at most L^k in grade k. Therefore if the earlier banks contain at most K sqrt(L) gadgets, the grade-k residual is bounded by C_(r,K) L^k sqrt(L); its top quotient is O_(r,K)(sqrt(L)) because t is comparable to L. Choose the constants K_0,…,K_r successively beforehand. Lower grades are unchanged by each correction. The neutral blocks that were not flipped add zero in every controlled grade.

Completion changes no free position, so the map from successful free words to full neutral guards is injective. At least three quarters of the 2^(L−O_r(sqrt(L))) free words succeed. This proves the stated entropy bound, without assuming exact equidistribution of small moment vectors.

## Interpretation

For an existing octic core, exact degree-four guards can be used at the ends independently, and each fixed cyclic move that wraps whole guards keeps the moment target. In a long available guard region the count loses a sublinear number of bits rather than a fixed fraction per slot. Guard length still sets the translation step, and the proof is asymptotic. This is a frozen sign statement; it does not realize guard edits on consecutive primes.