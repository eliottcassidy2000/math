# Exact nonlinear degree of every fixed-parity cap-three Gilbreath cone

The [389 seam carry](https://github.com/eliottcassidy2000/math/commit/eac4ff3a184f69dc00ea6564afed3c8833184a9b) shows a quadratic bit despite identical parity screens. On a general supplied cap-three seed, the exact Boolean degree of the apex high bit is determined by the *last nonzero Rule 90 row*, not by the size of the visible fold circuit.

Fix a seed parity tape p_0,…,p_h. Write the actual heights as p_i+2y_i with free binary high bits y_i. Let D_2 denote adjacent XOR, and set t to the largest depth with D_2^t p nonzero, or t=0 if p is all zero. The apex high bit has Boolean degree exactly t+1 in the y_i. More explicitly, if D_2^t p is nonzero then it is a row of ones (either it is the final singleton or the next row vanishes). The apex high bit is
```
XOR over i submask of (h−t) of
     PRODUCT_(j=i..i+t) (1 + y_j + p_j).
```
If p is all zero, simply use the Pascal XOR of the y_i at depth h.

**Proof.** The [top-height hull law](https://github.com/eliottcassidy2000/math/commit/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7) at cap 3 says an odd cell has high bit 1 precisely when all of its leaves are 0 or 3 (and their Pascal parity is odd, already guaranteed in this row). For a fixed leaf parity p_j, the leaf is 0 or 3 precisely when y_j=p_j. This gives the indicator product above, including the one-leaf case. Beyond the last odd row all comparisons use equal-parity parents. For equal parities, the high bit of their absolute difference is the XOR of the parent high bits. Transport the products by the Pascal stencil. Their leading monomials have distinct intervals of length t+1, so none cancels. The all-zero case stays exactly binary after dividing by two.

With h+1 seed sites, exactly two parity words give degree one, and for each d=2,…,h+1 exactly 2^(d−1) parity words give degree d. Indeed D_2^(d−1) is surjective onto length h+2−d and the all-ones target has a kernel of dimension d−1. Such a target vanishes at the next fold, so there is no double counting. In particular half the parity words have an apex high bit of full Boolean degree: an odd apex has height 3 at exactly *one* assignment of its high bits, y=p, and is 1 at every other assignment. This extends the cap-two syndrome to a clean obstruction: linear parity information alone cannot represent the integer high output. This is a supplied cap-three model, not an arithmetic claim about which tapes occur on consecutive primes.

An exhaustive Boolean-transform replay checked every parity/high-bit pair through nine seed sites (349,520 nonempty-seed pairs when lengths 2 through 9 are included), agreeing with the degree and the preceding parity counts.
