# The isotropic-rank recursion for the marked Witt Gram zero fiber

Joint follow-up to [Euler's Fourier law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/abc5c00121782c62d73dc8d40ff38d2865abb152/sources/frobenius-repeated-eigenvalue-witt-pfaffian-image.md), which handles arbitrary targets and multiple eigenvalues. For one common eigenvalue the zero fiber admits a smaller positive recursion and an exact tail exponent. The method also works in residue characteristic two.

Let O be a complete DVR with uniformizer pi, residue order q, and the standard perfect alternating form on O^(2r). Take m independent Haar columns, and let P(r,m,t) be the probability that their entire marked alternating Gram vanishes modulo pi^t. Set P=1 for t<=0, r=0 or m<=1. In the other cases, put d(k,m)=km-k(k+1)/2, and define
```
N(r,m,k)= product_(i=0)^(k-1) [(q^(2r-i)-q^i)(q^m-q^i)/(q^k-q^i)].
P(r,m,t)=sum_(k=0)^min(r,m) N(r,m,k) / q^(2rm)
           * q^(-(t-1)d(k,m)) * P(r-k,m-k,t-2).
```
An empty product is 1. N counts all residual column matrices of rank k with isotropic image: construct an ordered isotropic basis, divide by the number of frames of that subspace, then count surjective coefficient maps.

Fix one such residual matrix and choose k independent named columns as pivots. The pivot-pivot pairings must vanish to depth t; after earlier pivots are fixed, the linear pairings with them are independent over O/pi^t (their reduction is independent because the form is perfect). They cost q^(-(t-1) binom(k,2)). Once isotropic, the primitive pivot module in (O/pi^t)^(2r) extends to a symplectic frame. To see this, take dual partners pairing as the identity, then add pivot combinations to the partners to clear their alternating partner matrix one off-diagonal entry at a time, with no division by 2. The resulting hyperbolic block splits off. Each other column has prescribed reduction in the pivot span. Its k dual coordinates must vanish, costing q^(-(t-1)k(m-k)) jointly over the other columns. Its coordinates in the rank-2(r-k) symplectic complement remain independent uniform vectors in pi times that complement. Pivot coordinates then contribute nothing to residual pairings. Thus the residual Gram has a factor pi^2: the depth falls by two, not one. Non-isotropic residue matrices contribute zero. This gives the formula including k=0 and t=1.

Write s=min(r,m), E(r,m)=d(s,m) (with E=0 in the base cases). The exponent identity E(r,m)=d(k,m)+E(r-k,m-k) holds for every k in the sum. Normalize by q^(Et). The k=0 term is a delayed self-loop with coefficient A=q^(-2rm+2E)<1; every k>0 goes to lower dimension with constant coefficient B_k=N q^(-2rm+d(k,m)+2E(r-k,m-k)). By induction both parities of t converge to the *same* positive constant:
```
C(r,m)= [sum_(k>=1) B_k C(r-k,m-k)]/(1-A),  C(base)=1.
```
This proves P ~ C q^(-Et). When m>=r+2, E is strictly below binom(m,2): multiplying independent edge probabilities gives the wrong exponential rate, not just the wrong coefficient.

Example q=2, r=2, m=4: residue counts N by k are (1,225,3150). The exact zero counts at t=1,2,3 are 3376, 8359936 and 18623758336 out of 2^(16t). The t=2 count was also checked separately by enumerating the 4^6 alternating character probes and their kernel vectors via Euler's formula. The limiting constant is 75/32 and E=5, not 6.

## Transfers and scope

* [Farey slow/fast alignment](https://github.com/eliottcassidy2000/math/commit/8a7d2a2c36151f4af491e2dc384b060273b7e4c8) motivates first conditioning on a *complete* coarse partition. Here the rank-by-rank partition is exact; the two finer rails have one-digit linear costs and double-depth alternating costs.
* [Closed knight-tour weave](https://github.com/eliottcassidy2000/math/commit/9f5abf3a3b675219e5303b478c4c017ce6c26b77) motivates a conserved budget when stripping a layer. Here d(k,m)+E(r-k,m-k)=E(r,m) accounts for the residual budget in every pivot sector.
* [Zeckendorf/Jacobsthal delete-and-recurse count](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc) suggests implementing P by rank-indexed deletion with a two-depth return. The weights here are isotropic frame counts, not independent-set fugacities.

This computes every threshold probability for the content of the split, common-eigenvalue zero Gram, not the whole Smith profile or the global absolute-shtuka height bound. The residual symplectic form and prescribed pivot names are kept in the same frame during elimination.
