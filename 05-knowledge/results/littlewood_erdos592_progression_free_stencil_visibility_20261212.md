# Progression-free blindness: exact visibility for a finite polynomial stencil bank

2026-12-12. [Gauss's sparse polynomial-stencil theorem](https://github.com/eliottcassidy2000/math/blob/6a822940e909b0e49b9180b0651ceaa716e59e83/05-knowledge/results/gauss_erdos592_sparse_hidden_locally_finite_polynomial_stencils_20261212.md) correctly does not require the universal hidden set to be progression-free. This note identifies the exact extra obstruction for one growing input tag, and separates a bank-dependent hidden set from a universal one.

## Dichotomy for a finite bank

Let F be a nonempty finite set of distinct integer polynomials f(t), all positive and strictly increasing for all sufficiently large integer t. Read every f(t) unless it belongs to H, when the instrument gives an opaque symbol. Assume H has no nonconstant three-term arithmetic progression.

* If three distinct members satisfy f+g=2h identically, at least one of these three reads is always visible for all sufficiently large t. The values are pairwise distinct eventually, and any visible reading uniquely recovers t on the tail by strict increase.
* Otherwise, for every counting bound B(N) tending to infinity nondecreasingly, there is an AP-free H with |H∩[1,N]|≤B(N) that completely hides the bank on an infinite sequence. The tags can all be chosen in any prescribed residue class modulo any positive integer m. Thus the reports, even paired with all the bank's residues modulo m, have an infinite collision fiber.

Either case applies on a tail, so there is no issue from isolated coincident values or from signs of eventually positive outputs.

### Proof of the second case

Collect the finitely many positive integer constants that occur as 2f−g for distinct f,g in F, where the expression happens to be a constant polynomial. Choose every hidden value greater than the largest such constant (or greater than zero when there is none).

Build H by successively adding the entire batch {f(t): f in F}, with t arbitrarily large in the chosen residue class. Require the batch to lie above all earlier values and choose its minimum so large that the counting bound there can pay for the entire updated H. The progression constraints are then a finite list at each step:

1. Three new values in a progression would be a root of a nonzero polynomial by the hypothesis, since we avoid the finitely many pairwise coincidences.
2. One new value and two old values give a nonconstant polynomial equation in t.
3. Two distinct new values and one old value a give f(t)+g(t)=2a, or 2f(t)−g(t)=a after naming the midpoint. The first is nonconstant. The second is nonconstant or is an excluded constant. Thus neither equation can hold identically.

A sufficiently large tag outside the finite bad set exists. At each stage, neither old values nor new values are lost, so absence of three-term progressions persists in the union. Polynomial evaluation modulo m depends only on the chosen input residue.

## A common set cannot work for every affine bank

This failure is stronger than the single-bank example {t,2t,3t}. Even if the universal requirement is restricted to banks having **no internal polynomial progression**, it is impossible. A candidate H must be nonempty. Fix any a in H and test the two-read bank {t+a,2t+a}; for every positive t, the two reads together with a would form a nonconstant progression. The bank has no polynomial triple at all, yet it is never fully hidden by H.

In contrast, one arbitrarily sparse AP-free set **does** simultaneously work for all finite banks without an internal polynomial progression whose members are nonconstant, eventually positive and increasing, and have zero constant coefficient. Indeed, dovetail their countably many bank/modulus/residue requirements, adding one new batch for each visit. The mixed obstruction 2f−g can only be the constant zero, which is never an old value. The same finite exclusion argument works at every visit. In particular, for positive homogeneous linear taps, having three multipliers in arithmetic progression is the exact boundary for this kind of invisibility.

## Consequence for the ordinal reader

The three one-coordinate taps {1,2,3}, together with the sign reads already in Gauss's model, recover the exact signed difference at every coordinate for every AP-free H. This is a locally finite, linear bank. To compare with [the registered full-type copy for unbounded prefixes](https://github.com/eliottcassidy2000/math/commit/b31761d0b63d38be6f1df2741c40fe32229e66d3), store a low nonnegative correction making each high payload's total a distinct power of two. Exact signed differences then give the signed total difference. Its valuation gives the smaller exponent, and the difference and sign determine the larger exponent and orientation. Thus on this registered copy the taps recover the pair, not merely the difference. This identifies a precision boundary, not a negative coloring or a proof of [Erdős #592](https://www.erdosproblems.com/592).
