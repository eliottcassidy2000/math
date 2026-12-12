# A marked cross recovers orbit multiplicities from hidden transfer powers

Work modulo p in one tame character sector of the unscaled cyclotomic sheet observer. Denote the distinct positive occupied levels by d₁<⋯<d_s, and their multiplicities by m₁,…,m_s; let m₀ count fixed ports. Mark one orbit H of the deepest level d_s. [The deepest individual block inverse](https://github.com/eliottcassidy2000/math/blob/88bf9cc9de6400a4ef86a4b2a0355b34cdf238b3/05-knowledge/results/shannon_hidden_power_smith_profile_20261212.md) recovers the depth set from the dimensions of the (H,H) blocks of the successive hidden powers. It does not recover multiplicity.

**The same mark suffices to recover all multiplicities.** In addition to the self-block dimensions, read the dimensions of its source column at powers K,…,K^s and one target row at power K^s. No separate marked orbit at each level is needed. Knowing the total port dimension can replace the final target-row read. These are dimensions of projected linear spaces of hidden maps, not the rank of one arbitrarily chosen hidden endomorphism.

## The marked column is triangular

Use the [exact hidden block formula](https://github.com/eliottcassidy2000/math/blob/375e91d353fed2e0d136c7753ef8a8fe71ec9540/05-knowledge/results/cyclotomic-sheet-hidden-ideal-mixed-orbit-powers.md). Set w_i=p^(d_i−1). From the self-block sequence one gets w_s,w_(s−1),…,w_1. Now fix the source H and retain every target orbit in the column. At power j the dimension is
```
C_j = Σ_(i=j)^s m_i w_(i−j+1).
```
Indeed the j-th largest positive level through target d_i is d_(i−j+1), and the deepest source is at least as deep as it. The blocks are independent: each can be produced by a path supported on chosen individual orbit entries, so the dimensions add without a compatibility loss. All targets at level zero have zero block.

Starting with m_s=C_s/w_1, solve the triangular system
```
m_j = (C_j − Σ_(i=j+1)^s m_i w_(i−j+1))/w_1
```
down to j=1. This recovers every positive multiplicity.

At the final power s, fix the target H and retain every source. The first occupied landing on a surviving length-s path is d₁. Each positive source gives w_1 independent entries; each fixed source gives one. Thus the target-row dimension is
```
R_s = m₀ + w_1 Σ_i m_i.
```
Subtract to recover m₀. Alternatively the full port dimension is m₀+Σ_i m_i p^d_i. If the sector contains only fixed ports there is no marked deepest positive orbit and K is zero, so its dimension must be read from visible data instead.

## Untyped dimension counts can fail

Over F₃ compare two level-one orbits plus six fixed ports with four level-one orbits and no fixed ports. Both have total port dimension 12, individual deepest self-block dimension one, dim K=16 and K²=0. In general with just one positive level the global dimension counts a product m₁(m₀+w₁m₁). Here the products are 2(6+2)=4(0+4)=16. Thus knowing every *global* hidden-power dimension, the total size, and the marked individual self-block ranks still need not determine the port type. The marked column dimensions in this example are 2 and 4.

## Composite lengths

Apply the construction after the [prime-to-p character split](https://github.com/eliottcassidy2000/math/blob/2f558a21b9534c69772b239ab3033d97995bf6be/05-knowledge/results/cyclotomic-hidden-transfer-spectral-digit-filtration.md#composite-orbit-lengths-split-by-the-tame-character-not-by-the-whole-orbit). A sector of tame character order e contains a level-a orbit once for each original orbit of length p^a m with e dividing m. Recover its multiplicity at each level by the marked cross, using the visible dimension in sectors with only fixed ports. The order-indexed counts are then divisor sums of the original multiplicities, so ordinary finite Möbius inversion recovers the multiset of composite orbit lengths (assuming the tame character orders are labelled). This adds a marked inverse to the forward filtration. It does not recover the full seam maps or supply global Frobenius descent.
