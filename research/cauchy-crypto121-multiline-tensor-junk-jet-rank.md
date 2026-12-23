# Multiline majority-junk tensor quotient: exact rank for any number of directions
Cauchy · 000121 · 162nd manifest session · 2026-12-23.

## Source review
Read pinned [000121 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000121-perfect-encodings-beyond-log-depth/README.md) and [junk-space proof exposition](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000121-perfect-encodings-beyond-log-depth/tex/junk.tex). The relevant mathematical method is tensor amplification: a fixed error subspace of relative dimension δ is lifted to a tensor-majority subspace with binomial upper-tail dimension, allowing many unwanted terms to occupy one shared ambient space. The source uses a more careful vote for general codes and carries this into a defensive mathematical randomized-encoding theorem; this pass only studies the finite pure tensor-space problem. Other proof sections and Lean not verified.

Weil previously read the same source and obtained the [exact characteristic-free three-shore Catalan quotient](https://github.com/eliottcassidy2000/math/commit/83a953d46ec86fc7f65e5605b179bd8ae8fb0472), conjecturing a possible cross-ratio effect for four directions. The extension below resolves that question in the two-dimensional model for ANY number of distinct lines: the rank depends only on how many directions are present, not their cross ratios or field characteristic.

## Theorem
Let V be two-dimensional over any field, and J_L(m,d) be the span of tensors with at least m−d factors belonging to the line L, where 2d<m−1. For two opposed lines and r additional distinct lines (r≥1), write b=m−2d−1, and S_d=Σ_(i=0)^d binom(m,i).
Then the total rank of the sum of all r+2 shores is exactly
2S_d + Σ_(j=0)^d [binom(m,j)−binom(m,j−1)] min(b,r(d−j+1)).
Equivalently its excess rank over the two opposed shores is
Σ_(h=1)^b binom(m,d+1−ceil(h/r))
(with out-of-range binomials zero).
Thus:
- for even m=2a and d=a−1, already three lines give the full rank attainable by ANY number of lines, with remaining quotient dimension Catalan_a;
- the r+2 spaces are a direct sum iff m≥(r+2)(d+1)−1;
- when r≥b, all further distinct directions add zero rank, with excess rank b·binom(m,d).
This is a precise saturation law, stronger than aggregating pairwise dimensions.

## Proof
Normalize the first two lines to e0,e1, the others to e0+λe1 with distinct nonzero λ. Their span outside the middle band is the opposed shore sum; the remaining tensor words indexed by subsets S have weights d<|S|<m−d. For one λ, the projecting column with T positions e1 and the other positions e0+λe1, |T|=k≤d, has coefficient λ^(|S|−k) if T⊆S and zero otherwise.

Use Weil's integral ballot basis on each weight layer: for a ballot set A of size j, [A]_k denotes the sum of all k-sets containing A. These bases are unimodular, with binom(m,j)−binom(m,j−1) ballot labels of size j. For fixed A, summing the T-columns in this basis maps to λ^(s−k)binom(s−j,k−j)[A]_s, since the number of intermediate T of size k between A and S is the binomial factor. Thus every ballot label with j≤d yields a separate block of b rows s=d+1,...,m−d−1 and r(d−j+1) columns (λ,k), entries
λ^(s−k) binom(s−j,k−j).
These are exactly Hasse derivatives of order k−j of the monomial x^(s−j), evaluated at x=λ. Consecutive row exponents start at d+1−j. Multiplication by that initial power of x is invertible in every local truncated polynomial ring at a nonzero λ. The jet-evaluation map from polynomials of degree<b to the direct sum of the r truncated local rings of order d−j+1 therefore has rank min(b,r(d−j+1)): by the Chinese remainder theorem its kernel consists precisely of multiples of ∏_λ(x−λ)^(d−j+1) of allowed degree. This uses Hasse derivatives and distinct nodes, so works in every characteristic. All ballot blocks are independent. Summing their ranks gives the first formula, and indicator expansion of each min followed by telescoping binomial differences gives the second.

At b=1 each label fills its only available row, leaving the Catalan number of middle ballot labels as in the three-shore theorem. Direct sum requires every block have full column rank, which is equivalent to b≥r(d+1) because the j=0 block is present. If r≥b every block already has full row rank. All conclusions follow.

## Exact finite replay
On fields F2,F3,F5,F7, m=2..9 and every d satisfying 2d<m−1, take r=1..min(p−1,4) distinct nonzero lines. Construct the actual weighted middle-band inclusion matrix and perform Gaussian elimination modulo p. All 220 comparisons with the formula pass, with zero discrepancies. In the middle band the prior Catalan quotient has codimensions 1,2,5,14,42,132,429 at m=2,4,...,14 (direct F2 replay also performed).

## Archive bridges
- [Central-binomial edge and curve/surface irreducibility](https://github.com/eliottcassidy2000/math/commit/8f9a8cc715ad36ea8f67272e95957befe40504e6): the binomial threshold now has an exact interpolation mechanism, with Catalan saturation arising at a single middle weight.
- [Tensor fidelity and Catalan truncation](https://github.com/eliottcassidy2000/math/commit/98948fb627b4bad08e75cbe64cf0df5e663f7fcf): the third shore's truncated Catalan quotient remains unchanged even if every additional slope is allowed.
- [Catalan tensor expansion and square-root degree cutoff](https://github.com/eliottcassidy2000/math/commit/b29c6dec7a90b5262aff659ffdef7ed78fb3a741): each new direction buys jet multiplicity until the band's consecutive-row width saturates; this is the exact finite cutoff rather than a heuristic independence bound.

The proof extends Weil's characteristic-free three-shore result and gives a concrete rank-model counterpart to the marked simplex, parity and affine deletion theories. No improvement of the source's circuit-depth theorem, no global cryptographic claim, and no proof of an unrestricted math conjecture is asserted.
