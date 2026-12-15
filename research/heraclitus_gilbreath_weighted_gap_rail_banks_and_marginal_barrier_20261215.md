# Weighted unions of prime-gap rails and the marginal square-root barrier

Builds on [the affine singular-factor screen](https://github.com/eliottcassidy2000/math/blob/ab83d5dcc6e81e28b3ad9c974188585bcb904fe8/research/gilbreath-three-loss-short-interval-forces-off-rail-gaps.md). The square-root estimate for one rail was also obtained in parallel. Here we price a *union* of rails, allow any rail to be chosen at each gap, improve the single-rail logarithmic remainder, and identify what cannot be improved by one-gap upper bounds plus a total length budget alone.

## Bank theorem

Let Y=2X^(21/40), ℓ=log X. A rail (H,r), with 1≤r≤H, permits even gaps d=2(r+Ht), t≥0. The residues need not be primitive. Write
```
S(n) = ∏_{p>2, p|n}(1+1/(p−2)),
a(H,r) = S(gcd(H,r)),
A = Σ_rails a(H,r),     λ = Σ_rails a(H,r)/H.
```
For every finite bank and all sufficiently large X, the fraction of consecutive gaps wholly in [X,X+Y] that lie in the union is
```
O(min{1, √λ + A log(2+log log X)/log X}).
```
All constants are absolute and the estimate is uniform in the bank, which may be chosen after the interval is specified. For a primitive bank of B rails all with height ≥H, √λ can be replaced by √(B/H), and A=B. This prices arbitrary gap-by-gap switching, without summing individual square-root costs. For example B=o(log X/log(2+log log X)) and B=o(H) force a vanishing retained fraction. It is an asymptotic obstruction, not an explicit location fence or a resolution of Gilbreath.

## The shorter arithmetic remainder

For a cutoff D≥2, fix one rail and write K for the number of its positive gaps ≤D. If K=0 nothing is contributed. Factor out a(H,r). Any remaining odd squarefree divisor m supported on primes not dividing H requires one class of t mod m. Define g(m) multiplicatively on odd squarefree m by g(p)=1/(p−2) and zero elsewhere. Let P be the product of the K positive half-gaps; every divisor actually seen has its prime support in P. Thus the sum of S(d) over these gaps is bounded by
```
a(H,r) · [ K Σ_m g(m)/m + ∏_{p>2, p|P}(1+1/(p−2)) ].
```
The first sum is an absolute constant. The product is O(log(2+log(2P))): split at Z=max(3,log(2P)), use Mertens below Z (the ratio to the usual Mertens factors has an absolutely convergent product), and above Z use at most log P/log Z prime factors and a logarithmic cost O(1/Z) each. Since log P≤K log(2D), the bracket is O(K+log(2+log(2D))), absorbing log(2+K) into K. Using K≤1+D/(2H) gives the total weight up to D as O(Dλ + A log(2+log(2D))).

## From pair counts to consecutive gaps

Use the two-form interval Selberg upper bound O(Y S(d)/(log Y)^2) for each positive even d≤ℓ². Sieve n and n+d; translation of the starting point does not change the O(1) residue-class error per modulus. For the sieve method see [Green and Tao](https://www.numdam.org/item/JTNB_2006__18_1_147_0/). [Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives ≫Y/ℓ primes in [X,X+Y]; its forward interval at the left endpoint is contained in our window. The number of consecutive gaps wholly within the window is one less than the number of primes. Gaps longer than D are disjoint and at most Y/D in number. Consequently the retained fraction is at most an absolute constant times
```
ℓ/D + Dλ/ℓ + A log(2+log(2D))/ℓ.
```
For 0<λ≤1, choose D=min(ℓ²,ℓ/√λ). The cap at ℓ² costs an extra O(1/ℓ), absorbed by the A term for a nonempty bank. If λ>1 use the trivial fraction bound. If H≥ℓ² and r=1, the cutoff ℓ² leaves only the twin shift and the actual remainder improves to O(1/ℓ).

## Why the exponent cannot come from marginal bounds alone

Consider abstract nonnegative integer counts n_d with just n_d≤C Y S(d)/ℓ² and Σd n_d≤Y. For the canonical single rail, take its first positive t=1,…,K with K=floor(cℓ/√H), put floor(c'Y/ℓ²) counts at each of those shifts, zero elsewhere. For fixed small positive c,c' and 1≤H≤c²ℓ²/4, K is comparable to ℓ/√H. The individual bounds hold since S(d)≥1. Their total length is O(c'Y H K²/ℓ²)≤Y, while the count is ≫Y/(√Hℓ). There is no claim these counts come from a sequence of prime endpoints; the obstruction is to any improvement using only those marginal inequalities and the length budget. The missing information is adjacency or shared endpoint compatibility.

Archive distinction: [partial prime-class coverage](https://github.com/eliottcassidy2000/each-problem/blob/1e0a4aebd2d1361ffaffbcf8d6221134ea69d64c/gilbreath/terminal-wheel-phase-multiplicity-deletion-bound.md) preserves endpoints and loses gap-length costs; the bank calculation does the reverse. [Live repair coordinates](https://github.com/eliottcassidy2000/math/blob/11b9555814705344daa95007816f772f83fc2a6e/research/heraclitus_gilbreath_three_loss_live_repair_coordinates_20261215.md) retain the missing intermediate prime and illustrate an independent way to recover some adjacency information. Neither marginal admits a converse for actual prime gaps.
