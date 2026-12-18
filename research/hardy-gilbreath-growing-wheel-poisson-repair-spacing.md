# Poisson spacing on the growing quadratic repair wheel

Extend the [single-index rarity law](https://github.com/eliottcassidy2000/math/blob/d192c7dec7dbfeed3df309f19ae23847ad55c0a1/research/littlewood-gilbreath-growing-wheel-repair-count-law.md). Keep its fixed quadratic F, fixed finite nonempty distinct integer offsets E, irreducibility of every F+e over Q, and fixed finite excluded primes B. Sample the initial index uniformly modulo the product of the included primes p≤z. In the **CRT wheel**, on H=floor(lambda log z) consecutive indices, the counts for the different offsets converge jointly to independent Poisson variables of means lambda C_e, where C_e is the singleton constant in the rarity law. Consequently the count of indices with any possible repair is Poisson with mean lambda sum_e C_e. A uniformly chosen repairable index has the same Poisson law for future repairable indices in such a window (not counting itself); in particular its rescaled forward gap has exponential survival exp(-lambda sum_e C_e).

This is an unconditional wheel limit, not a result about actual prime endpoints. The averaging argument is of the [Gallagher–Kowalski Euler product type](https://people.math.ethz.ch/~kowalski/singular-series-distribution.pdf), but here the model probability is exact by CRT, with no prime-tuple hypothesis.

## Uniform tail on distinct names

For an ordered list of r distinct marked pairs (h_j,e_j) with 1≤h_j≤H, consider G_j(X)=F(X+h_j)+e_j. Two distinct names yield distinct quadratics: for unequal shifts the linear coefficients differ, and for equal shifts the constant coefficients differ. They remain irreducible over Q. Thus all pairwise resultants are nonzero integers, and their product has size O((2+H)^C) for fixed r,F,E by the determinant definition of the resultant. At any good prime not dividing that product, the root sets of the G_j are disjoint. The root count of G_j is always the unshifted root count r_e(p) of F+e.

Divide the CRT probability of simultaneous survival by the product of singleton probabilities. Its local ratio is
```
L_p=(1−|union of the shifted root sets|/p)/product_j(1−r_(e_j)(p)/p).
```
For p large in terms of r, L_p=1+O_r(1/p²) unless p divides the product of resultants, and L_p=1+O_r(1/p) even then. Take y=c log H for a sufficiently small fixed c>0. Uniformly in all distinct names, the product of the ratios over y<p≤z is 1+o(1): the exceptional primes contribute at most O(log H/(y log y)), since each is >y and their product is O((2+H)^C). The nonexceptional sum is O(1/y). If any small-prime factor is zero, the joint probability is simply zero and the same factorization still holds.

## Exact average of the small-prime ratios

Let M be the product of the included primes ≤y. By the elementary Chebyshev bound the choice of c ensures M≤H^(1/2). For fixed colors e_1,…,e_r, average the truncated product over h_1,…,h_r independently uniform mod M. Fixing the starting index mod p, the h_j make the shifted addresses independent uniform residues. Consequently the numerator's average at p equals exactly the product of the singleton survival probabilities, and the average ratio is one. CRT makes this true simultaneously over all p≤y. The pointwise product is O((log(2y))^C) by ordinary Mertens and r_e(p)≤2. Replacing residue boxes by [1,H]^r therefore costs O_r(M/H) times that bound. Excluding repeated names costs at most O_r(1/H) times the same bound. Thus the mean ratio over distinct names is 1+o(1).

The proof also works with one extra marked pair (0,e_0) fixed: at each p, average the offsets h_j conditional on the survival of the fixed pair. They remain independently uniform in the average and the same ratio has mean one after dividing by the fixed pair probability. The resultant bound and all other estimates are unchanged. This gives the asserted conditional (forward-spacing) version, first for each given e_0, and then for an unspecified surviving offset by the single-index uniqueness law.

## Factorial moments

For any fixed mixed factorial moment, sum the joint survival probabilities over distinct names. The preceding mean ratio and the singleton asymptotics show that it tends to the product of the corresponding powers of lambda C_e. This includes moments whose colors differ at the same shift, since distinct colors at one shift describe distinct marked pairs. These are all factorial moments of independent Poisson variables, which determine the limiting law. Multiple survivors at one index occur somewhere in the window with probability O(H/log² z)=o(1), by the single-index theorem; hence counting indices or marked repairs gives the same limit. In the conditional version, one can instead deduce the forward gap directly from the event that the sum of the future marked counts is zero; multiple marks at the origin have conditional probability o(1). No uniform estimate over a fixed, nonrandom starting interval is implied.
