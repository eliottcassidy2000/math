# Exact sparsity and counts of last-step Pascal collisions at odd widths

The [complete zero-padding classification](https://github.com/eliottcassidy2000/math/commit/4167103c6462e0e6b02858f9f021426865806779) identifies when the last zero is necessary. Here we ask how sparsely that hidden difference can be witnessed. Use odd n=1+Lq with dyadic L≥2 and odd q>1. Let D be the support of the unique nonzero difference invisible to the first n−1 padded outputs. By the [earlier kernel formula](https://github.com/eliottcassidy2000/math/commit/42671eec130e3ce2477e0ff3e0ce4dcf1f8250d2), D is fixed by the Pascal transform on the first n outputs and is a disjoint union of B runs
D_h={Lh+1,…,Lh+L}
with even high addresses h≥2. Here B is a power of two. The exact minimum number of input ones *per tape* in an indistinguishable pair at pad n−1 is
```
BL/2                 if B≥2 or L=2;
L/2+1                if B=1 and L=4;
L/2+2                if B=1 and L≥8.
```
When B≥2 the number of unordered support-minimal pairs is 2^(B−1) for L=2, and binom(B,B/2)/2 for L>2.

**Why changing a whole run is diagonal after a triangular transform.** Two guarded inputs that differ on D must alternate in opposite ways on each D_h. Any common ones add to the length-L/2 count in both members. Start with all odd positions of D occupied. Its Pascal read on any run D_h has just one 1, at its first interior position: for low digit l>0, the parity of eligible high addresses is one because P(1_D)=1_D, the odd-high endpoints cannot enter an even-high row, and among low digits 1,…,L−1 there are 2^wt(l)−1 valid submasks. Retaining only odd low inputs leaves 2^(wt(l)−1) submasks for odd l, odd exactly at l=1. At the right endpoint the odd inputs never enter.

Toggle the occupancy of a full run D_j. On each D_h this changes **all** the Pascal output bits by the same scalar 1[j is a submask of h]. On interior positions this again follows from the odd count of nonzero low submasks. On the right endpoint it follows from (j+1)⊆(h+1) iff j⊆h, both j,h even. The matrix of these scalars on the high addresses is triangular with unit diagonal, so the set of output runs flipped can be chosen freely and determines the input run flips. Weight on D is therefore a sum of B terms independently equal to 1 or L−1. To tie the two original Pascal weights we need half the bits of D occupied. For L=2 every output run is already balanced; for L>2 precisely B/2 output runs must be flipped. When B≥2 this proves optimality without any common input ones and gives the exact binomial count, divided by two for exchanging the tapes.

**The one-run correction is sharp.** If B=1 and L>2 no pure alternating pair balances the weight. A single shared input index below or outside D affects at most a power of two output bits of the run (or none): a nonzero low digit tests its low submasks within 1,…,L−1; low digit zero contributes on all L, only the last endpoint, or nowhere according to the two high-address tests. Starting with the single odd-output hit, a single added input would need support size L/2−1 or L/2+1, depending on whether it also cancels that hit. For L≥8 both are odd and greater than one, hence impossible. The low inputs {L/2,L−1} achieve balance: size L/2−1, excluding the original first hit. At L=4 the single low input {3} achieves it. These low corrections are separated from D (h≥2) and from one another, so the guard remains valid. This proves the stated minima.

For width 27 there are two length-two runs D={21,22,25,26}. The background search found the support-minimal pair {21,25} vs {22,26}, both of original weight 3. The theorem shows there are exactly two unordered support-minimal pairs at that width. The result is about the guarded binary-interior model, not arbitrary prime-gap rows.
