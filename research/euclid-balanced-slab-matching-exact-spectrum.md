# Exact spectrum of transversal refresh on a balanced slab

This extends the [random-matching quadratic argument](https://github.com/eliottcassidy2000/math/blob/5c5b9a37d5ac6b8a97d13c0d4b29a20ef01c49a0/research/hadamard-halfweight-fifteen-cubic-gauge-random-matching-proof.md), using the balanced slice and opposition of the [slab atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fe438dc2ce5e03b363eab19208ef4e30525a848c/abstract-concepts/slab-five-state-converse-and-signed-automorphism.md). The refresh operator and degree-test eigenvector are from [Amireddy–Behera–Srinivasan–Sudan, §3](https://arxiv.org/html/2507.03193v1). Here the signed expansion evaluates the eigenvalues exactly instead of bounding the contributing matchings in absolute value.

Given an m-subset X of 2m names, choose a uniform perfect matching between X and its complement, and let Y take one endpoint of each pair independently and fairly. Call the operator W. It is self-adjoint and permutation invariant (equivalently, choose a uniform matching and then take two independent transversals). On Johnson layer j its eigenvalue is 0 for j odd and, for j=2r, is
```
lambda[2r] = binom(2r,r) r! / (4^r (m)_r).
```
The eigenvalue is 1 on constants, and for m>=2 the largest nonconstant eigenvalue is exactly 1/(2m).

To prove this, the permutation-invariant W is scalar on each Johnson layer. Evaluate it on the standard product of j disjoint coordinate differences, at an input X where the first coordinate in every difference belongs to X and the other does not. The function there equals 1. Put z_i=2*1[i in Y]-1 and expand the product of (z_i-z_j)/2. On a fixed matching the expectation of a term is zero unless the selected coordinates consist of whole matched pairs, since otherwise some independent fair sign appears only once. Thus j odd gives zero. For j=2r, exactly binom(2r,r) choices select r names from either shore; a uniform matching pairs their two selected sets to each other with probability r!/(m)_r. The expansion sign (-1)^r cancels the product of r opposite-sign pairs. The successive even-eigenvalue ratio is (2r+1)/(2(m-r)), less than 1 throughout the available range.

## Degree tests without any complement assumption

For any nonzero polynomial function of degree at most d, even with coefficients in an abelian group, write S for its support and rho for the uniform fraction of the slice in S. On every transversal cube containing X in S its restriction is a nonzero polynomial of degree at most d, and is nonzero on at least 2^(-d) of that cube (induct on a nonzero coordinate difference; a nonzero constant needs no test). Thus Pr(X,Y both in S) >= rho*2^(-d). The exact spectrum above bounds that joint probability by rho^2+rho(1-rho)/(2m), so
```
rho >= (2m*2^(-d)-1)/(2m-1).
```
Use zero instead when the expression is negative. This gives 2/9 at d=2 on the 14-of-28 slab, without complement parity, and gives a positive finite guarantee for any d with 2^d<2m. At fixed d the additive error from 2^(-d) is O(1/m); a degree-d monomial has support (m)_d/(2m)_d and shows that an O(1/m) loss is generally necessary. The bound is not a classification of extremizers. For d=1 parity of two sites tested for equality attains it over F2.

## Rule 90 and Gilbreath: sharp parity-only consequence

On a binary lane restricted to a balanced weight, compare any two Rule 90 output bits, or two XORs of output bits. Their disagreement is the parity of the symmetric difference of their Pascal/Lucas source masks. It is deterministic for an empty or full difference mask. For every other mask the disagreement probability lies between (2m-2)/(2(2m-1)) and 2m/(2(2m-1)), by applying the degree-one bound over F2 to each nonconstant polarity. A two-source difference attains the upper endpoint; adding a constant flips it to the lower one. This is a statement about uniform balanced binary lanes, not about prime-gap law, integer heights, or the first column of Gilbreath's array.

For a replay, on the fixed input X, sum the signed product-of-differences over all Y, weighting Y by k!(m-k)!/(2^m m!) for k=|X intersection Y|; these are precisely the compatible pairs of matching and transversal. This recovered every claimed layer for m=2,...,8, including the vanishing odd ones.
