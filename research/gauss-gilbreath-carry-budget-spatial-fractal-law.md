# Where low-precision Gilbreath reads live: a tilted binary fractal

The [geometric width law below half-depth precision](https://github.com/eliottcassidy2000/math/blob/f93aad35a59e0316d1d47b653a9b8f77f314ee9b/research/cauchy-gilbreath-dyadic-carry-large-deviation-precision.md) counts how many bits each retained fold needs. There is also a spatial law. At depth 2^k−1 with precision cutoff L/k→a∈(0,1/2), sample a fold slot uniformly among those with carry count c<L. Write its Pascal position as binom(i+j,i), and plot (i/2^k,j/2^k) in the unit triangle. The location converges to a two-state binary Markov measure, **independently of the geometric bit width**. That measure is singular and exact-dimensional, with dimension
```
(log λ(z)−a log z)/log 2 = 2−I(a)/log 2,
```
where z∈(0,1) solves z d(log λ)/dz=a for T(z)=[[3,z],[1,3z]]. The measure interpolates in dimension from the Sierpiński value log₂3 to 2, as a increases from 0 to 1/2.

## Generating the limiting location

Read the binary digits of the two scaled coordinates from **most significant to least significant**. Start the reversed carry chain at b=0. For every bit pair (u,v) and incoming forward carry h∈{0,1} with floor((u+v+h)/2)=b, choose that edge with probability
```
z^b ℓ_h / (λ(z) ℓ_b),
```
where ℓ is the positive left Perron vector of T(z). Output (u,v) and continue at state h. The edge probabilities sum to one by the left eigenvector equation. The reversed chain is needed because a finite spatial cell specifies the **high** digits rather than the homologous low digits.

For a fixed prefix of length d with lower carry state h and prefix carry total q, the number of completions at exact width w is the coefficient of index L−w−q in (T^ (k−d))_(0,h). The saddle proof in the width law applies to this matrix entry as well: its spectral prefactor changes from r_0ℓ_0 to r_0ℓ_h, where r is the right Perron vector. Dividing by the total at width w gives exactly λ^(-d) z^q ℓ_h/ℓ_0 in the limit. This does not depend on w. The geometric domination for width tails gives joint convergence, including independence of width and the infinite spatial address. The omitted top diagonal is negligible at a>0, as in the original saddle.

## Dimension

For any realized high-digit prefix, a bit pair with u+v=0 or 2 can leave its reverse incoming carry h ambiguous, so one must sum the telescoped product over compatible paths. Instead sum the product over compatible internal carries. For a prefix of length d, the carry recursion forward is deterministic given the **single** boundary carry h at its lower end; thus there are at most two compatible carry paths. If both exist they differ only along the trailing run at the *low* end of bit pairs u+v=1, up to the first pair with sum 0 or 2 (which synchronizes the output carry). That length is o(d) almost surely under the reverse tilted law: conditional on either state there is a uniformly positive chance of a pair with sum 0 or 2, so a union bound over runs and Borel–Cantelli applies. Hence the log mass of its spatial dyadic square differs from the log probability of the realized carry path by o(d). The carry chain is irreducible and has stationary mean a for the carry, from differentiating the Perron eigenvalue. The ergodic theorem gives cylinder dimension (log λ−a log z)/log 2.

To pass to balls, under either state each symbol 0 and 1 in either individual coordinate has a positive conditional probability bounded away from zero. Almost surely no coordinate has a run of length εd among its first 2d digits for all large d, for any fixed ε>0, by summing the exponential union bounds. Thus a radius 2^(-d) ball is contained in the coarser dyadic square of depth d−o(d) about the realized point, whereas the square at depth d+2 is contained in the ball. The cylinder estimate then gives the same dimension for balls. Since I(a)>0, the measure is singular in the plane.

The [valuation-one layer in actual prime windows](https://github.com/eliottcassidy2000/math/blob/fac5f577de00b40bf38bfe0b4c88c7e85f48832b/research/gauss-gilbreath-dyadic-mod-eight-first-carry-ledger.md) gives finite arithmetic examples of the register; the [shifted-staircase binary rank clock](https://github.com/eliottcassidy2000/math/blob/69b01ed73a8c51e3bdfca630bf24a4bdc5d26437/research/gauss-opposite-star-staircase-rank-clock.md) is a different dyadic measure. The present theorem describes eligible slot addresses, not the fold values or which bits prime adjacency forces.
