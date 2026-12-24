# Full apex leading-unit coverage at the first ramified boundary

Continue the [first residue window](https://github.com/eliottcassidy2000/math/blob/0fd060b2c712eab05f4df60cd1f8bbbc20a0d6ee/research/lagrange-cyclotomic-first-residue-window-and-apex-inversion-law.md). For every odd prime p, at n=2p−3 and 2p−2, the sharp valuation is r=p−1. Set j=n−p+1. For all tournaments the first digit, with π=ζ−1, is

    F_T(ζ)/π^(p−1) mod π = j! P_(p−1)(T) + (j+1)(j−1)! mod p.

At these two orders a single apex over a transitive list achieves every digit for p≥5. At p=3 the order-four apex gives all three digits and the order-three tournaments give both nonzero digits but not zero.

## Two sources of the offset

In the Stirling expansion, terms with k≥p have valuation above p−1 unless k=n, e=0. That single term contributes −n!/p=+(j−1)! mod p because p/π^(p−1)=−1 mod π and n−p=j−1. For j≤k<p, the surjection reduction applies as before. If m≥p, the only survivor has m=n and k=j: m−(p−1)≤j, with equality only at m=n. If m<p, parity again forces m=k=j. Thus the extra Stirling diagonal contributes j!, completing the offset.

## A second difference builds all residues

Every directed cycle meets the apex, so the packing sum at excess p−1 is just twice the count of directed p-cycles. Write m=n−1, let x_i indicate that the apex beats list vertex i, and count chains with first and last list indices i<k. There are binomial(k−i−1,p−3) chains with those endpoints. Lucas gives exactly the coefficients 1,−2,1 at distances p−2,p−1,p and zero elsewhere (in the actual possible range). Put L=m−p+2 and b_i=1−x_(i+p−2) for 1≤i≤L, extended by b_(L+1)=b_(L+2)=0. The count mod p is

    Σ_(i=1)^L x_i (b_i−2b_(i+1)+b_(i+2)).

* At n=2p−3, L=p−2 is odd and all x_i in the sum are independent of the b_i. Choose b alternating and ending in one. The coefficient 1 at the right end and the (L−1)/2 coefficients +2 give every integer from 0 through L. For p≥5 there is a coefficient −2; taking that and the terminal +1 adds −1, giving all residues. For p=3 this branch is simply the two order-three tournaments.
* At n=2p−2, L=p−1 is even and the sole overlap is x_L=1−b_1. With alternating b ending in one, x_L=1. There are L/2 coefficients −2, (L−2)/2 coefficients +2, and the mandatory terminal +1. Thus the odd integers from 1−L to L−1 occur, all distinct mod p and none zero. Take b identically zero for the last residue.

This is exact coverage of the leading digit at this boundary, not of later cyclotomic digits. The literal chain count and the three-distance rule agreed on 789,708 apex boards at p=3,5,7,11.

## Comparisons

* The archived [385–49–11 dyadic Pythagorean rail](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md) attaches different geometric outcomes to adjacent arithmetic rails. Here the two orders are differentiated by one overlap cell, not by a Pythagorean identity.
* The [marked Moore/Pollock/Fermat certificates](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md) keep the common-neighbor center before averaging; the cycle proof similarly keeps both endpoints until Lucas has suppressed all other seam distances.
* The [missing-index forest](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_joint_marked_spectrum_optimal_forest_20261210.md) separates demand vertices that can and cannot share an axis. Here the one forced common bit is kept explicitly; treating both banks as independent would give an incorrect proof.
* In [Plasma's two-block Collatz dictionary, L126–200](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/two_block_words.tex#L126-L200), a carry is the difference of two neighboring sign bits, with no independent-pair assumption. Here the carry detector is a second difference with a literal one-bit overlap at even order. This is a structural comparison, not a Collatz reduction.
