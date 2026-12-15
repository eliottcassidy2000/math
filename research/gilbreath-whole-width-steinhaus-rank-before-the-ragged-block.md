# One whole-width Steinhaus ribbon before the ragged block

At width 4096, the [anchored prime rank](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md) forces the **complete physical blocks** of a hypothetical sufficiently late first-failure terminal word to have rank at least 4095. The missing direction is shared across *both* the low and high residue banks, not only across the high bank. Using one whole triangle rather than multiple smaller ones gives a lower bound of **44,693,511** actual odd cells in the same unclipped collar (44,697,607 if the final height is even). The existing cutoff 17,043,456 suffices.

## One shared correction on the complete blocks

Write s=Ph+n0, K=n0+1, where s is the last earlier wall depth with height one. Let v_u be the column of corrected terminal bits at addresses Pv+u for 0≤v<h; we are deliberately discarding the last, potentially ragged block. Let I(v) be the unique Newton interpolation polynomial in the block coordinate q of degree at most h−1 agreeing with v at q=0,…,h−1. Write B_h(q)=binom(q,h) modulo two.

The [low and high unfolding formulas](https://github.com/eliottcassidy2000/math/blob/a20c4262723af1b6b5e13e6595211a0781527d33/research/gilbreath-high-residue-ribbons-and-outside-xor-mass.md) show that the unfolded column U_u always satisfies
```
 U_u(q) = I(v_u)(q) + alpha_u B_h(q).
```
For high u, their formula is already in this form. For low u the whole column is interpolation of degree at most h, using the final block as well; the difference from I(v_u) vanishes at the h complete block indices and so is a multiple of B_h. Equivalently, directly apply Lucas to the Newton polynomial of degree s: after fixing u, every term is a scalar times binom(q,j) with j≤h. Removing the h sample values leaves exactly one common direction, regardless of what entered the final block.

The P anchor columns are independent. Evaluation on the anchor sample takes the displayed identity to a matrix factorization with rank at most rank([v_u])+1. Consequently the actual complete-block matrix has rank ≥P−1, and h≥P−1. In particular s≥P(P−1)=16,773,120, nearly twice the earlier two-ribbon bound. No final-parity correction occurs in these complete top blocks.

## Count the disjoint budget

Each complete block generates a triangular region in its own physical columns, so these Steinhaus triangles are disjoint. At age e they occupy residues 0,…,P−e−1 inside the complete top blocks. Since their top rows contain P−1 independent words, use the [rank-(P−1) weight bound](https://github.com/eliottcassidy2000/math/blob/a20c4262723af1b6b5e13e6595211a0781527d33/research/gilbreath-high-residue-ribbons-and-outside-xor-mass.md) to pay at least
```
 D(P) = 2P^2 − 13P/2 + 3 − (2P−2) = 33,519,621
```
at P=4096. For every remaining residue u≥P−e, the [all-age motifs](https://github.com/eliottcassidy2000/math/blob/438566350e417928913ae27dfd55de937d0cc194/research/gilbreath-all-4096-ages-motif-and-ribbon-mass.md) pay at least one odd cell. There are P(P−1)/2 such row/residue slots. Discard possible extra odd cells in the above-ribbon residues rather than counting them twice.

Among exterior slots, the legal triples at transition e→e+1 have parent residues u,u+1 with P−e≤u≤P−2; the child is at u. Exclude u=(s−e) mod P, the one address where the block multiplicity can change. Before exclusion there are (P−3)(P−2)/2 triples over e=0,…,P−2. The excluded seam appears only for K+1≤e≤P−2, hence deletes at most P−3 of them. Each surviving triple needs a multiplicity of at least two somewhere because its three multiplicities cannot all be odd. A slot meets at most three triples. The extra exterior charge is therefore at least ceil((P−3)(P−4)/6)=2,791,426. The endpoint correction can lower actual count by at most P for odd final height and zero for even final height.

This is a necessary lower bound for a late failure, not an upper bound on the actual prime collar or a proof of Gilbreath's conjecture.
