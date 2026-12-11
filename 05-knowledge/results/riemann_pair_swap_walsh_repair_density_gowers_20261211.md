# Even many two-bit swap symmetries force near-half Walsh repair

Let w: F₂^N→Z lift h(x)=binom(wt(x),2)+c modulo 2, with Walsh coefficients divisible by 2^(N−2). Suppose w is invariant under each of b disjoint coordinate transpositions, independently. It need not have any invariance between the pairs or on the other coordinates. Then, uniformly over the lifts,
```
Pr_uniform(w=0) = O(sqrt(log(2b)/b)).
```
Consequently for b→infinity the exterior repair density is at least 1/2−O(sqrt(log(2b)/b))−O(2^(−N/2)) in even rank. It is not enough to replace a large symmetric block by many pairs: a positive limiting density saving in these simplex coordinates requires breaking all but a bounded number of independent disjoint swap symmetries. This is a statement about symmetry of the weights, not of their support.

## Step-two fibers put the nonlinear terms one additive degree lower

Condition on the coordinates outside the b pairs and on which pairs have odd weight. Odd-weight pairs remain fixed at weight 1 (their orientation is irrelevant). The other m pairs have weights 0 or 2, independently and uniformly, represented by t_i∈F₂. Before conditioning m has Bin(b,1/2) law. Consider the restricted integer function in its Boolean monomial expansion
```
w(t) = constant + Σ_i a_i t_i + Σ_(|S|≥2) b_S prod_(i∈S) t_i.
```
Every a_i is odd: moving a single active pair from 00 to 11 flips the prescribed quadratic parity. Every b_S is divisible by 2^(2|S|−2). Indeed the original Walsh condition is equivalent, by the Boolean χ-basis triangular change, to divisibility by 2^(j−2) for monomials of degree j≥2. With the pairs symmetric these coefficients are Newton coefficients in the pair weights. Changing each designated weight by two is Δ²+2Δ in that variable. Expanding the product over |S|=j distinct variables, a term of total difference order j+i carries an extra factor 2^(j−i), giving the claimed 2^(2j−2) in every term.

Reduce a nontrivial Fourier frequency modulo 2^k to odd frequency s over modulus 2^h, 1≤h≤k. In its phase, a monomial prod t_i divided by 2^a has additive degree at most |S|+a−1 over F₂. This is the elementary monomial form of the [Tao–Ziegler nonclassical degree convention](https://arxiv.org/abs/1101.1469): applying an additive difference reduces ordinary monomial size, or leaves that size with an extra factor of 2, each lowering the degree bound. Thus every nonlinear term that survives the modulus has phase degree at most h−1, since j+(h−2j+2)−1=h−j+1≤h−1. The remaining linear phase
```
F(t)=product_i exp(2πi s a_i t_i / 2^h)
```
has one higher additive degree.

## A tensorized Gowers bound

A degree-(h−1) phase has trivial h-fold multiplicative difference. Repeated Cauchy–Schwarz therefore bounds the Fourier bias of the full phase by the U^h norm of F. For one bit, an h-cube contributes 1 if one increment is zero, and −1 otherwise: the h-fold additive difference with all increments 1 is ±2^(h−1) times the odd numerator. Consequently its U^h norm to the power 2^h is exactly 1−2^(1−h). Tensor over the m independent coordinates to obtain
```
|E exp(2πi s w/2^h)| ≤ (1−2^(1−h))^(m/2^h) ≤ exp(−m·2^(1−2h)).
```
For h=1 the first bound is zero when m>0, and for m=0 use 1. Fourier inversion gives every residue mass modulo 2^k at most 2^(−k)+exp(−m·2^(1−2k)). Averaging over m~Bin(b,1/2) bounds the second term by exp(−c b/4^k) for an absolute c>0. Take 4^k comparable to b/log b with a sufficiently small constant. The stated bound follows because an integer zero is in the zero residue class of every modulus. All steps are uniform in the outside coordinates and in the lift.

This explains why finite pair-invariant optimizations can be useful at small rank but cannot supply sparse repairs asymptotically. The argument does not give a lower bound when the weights break these independent swaps, even if the zero set still has the swaps as automorphisms.

## Archive draws

- [Gowers cancellation and effective order](https://github.com/eliottcassidy2000/math/commit/6f6ee8c91de7d39caf4993715f6b4705edc92870): isolate the leading additive degree before using a norm bound.
- [Artin quadratic signatures of phases](https://github.com/eliottcassidy2000/math/commit/0c40f0c0a931af2064270884034b3cabdad67b3f): distinguish a lower-degree phase from a genuinely new depth.
- [Pair invariants in the tournament reflection atlas](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0): record exactly which swaps the lift retains instead of assuming the full support symmetry.
