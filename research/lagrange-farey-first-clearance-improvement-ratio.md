# The first clearance improvement and inverse waiting time have the same limit law

For uniform phase t put α=min_{u≤N}||ut||; let D_N be the least denominator beyond N with strictly smaller clearance β=||D_N t||, and let J_N=β/α (ignore the null rational exceptions). The density of J_N on (0,1) is
```
f_N(j)=2 Σ_{u≤N<d, gcd(u,d)=1} 1/(d+u j)^2.
```
Uniformly on this interval,
```
f_N(j) = (12/π²) log(1+j)/j + O(log(2N)/N).
```
The expression at j=0 is defined by continuity. In particular J_N converges in total variation, its limiting CDF being (12/π²)(−Li₂(−j)). This is exactly the limiting law of N/D_N from the [marked persistence law](https://github.com/eliottcassidy2000/math/commit/196ae9b37220799a980cb853f366cc0fc5249209). The equality is distributional, not a pathwise identity, finite equality, or independence assertion. The limiting mean improvement ratio is (12/π²)(2 log 2−1).

## Exact change of variable

Use the paper's named cell with current denominator u and first new denominator d. On the left Farey half with old endpoint error α, the new error is (1−dα)/u; it is in [0,α) and hence is the actual nearest-integer error. Indeed for opposite denominator v and first positive combination d=v+mu the relation vα+u times the opposite error equals 1, and the floor choice m leaves residual in [0,α). Thus α=1/(d+u j). Physical time has differential dα/u on each half cell; the derivative of α in j has magnitude u/(d+u j)^2. Reflection gives the factor two. In particular the exact partial cell mass for J_N≤j is 2j/[d(d+uj)], rather than the full 2/[d(d+u)].

## Quantitative convergence

Möbius inversion writes the density as
```
2 Σ_{e≤N} μ(e)/e² · Σ_{1≤a≤M<b} 1/(b+aj)^2,   M=N/e.
```
For each a the positive decreasing sum over b>M differs from its integral from M to infinity, 1/(M+aj), by O(M^-2), uniformly in j∈[0,1]. Summing over a gives O(M^-1). The integral over a in [0,M] is log(1+j)/j, and the discrete error is again O(M^-1) by monotonicity, including the cell cut by the noninteger M. Sum the errors over e with weights 2/e² and extend the Möbius constant sum: these cost O(log(2N)/N) and O(1/N), respectively. Integrating the uniform density error gives a CDF error O(j log(2N)/N). This proof uses the exact physical length of each Farey cell, not a sampled limit or independent renewal approximation.

The same calculation before marginalizing gives limiting joint density 12/[π²(s+xj)^2] for current scaled denominator x∈(0,1), next scaled denominator s>1, and ratio j∈(0,1). On bounded rectangles this is primitive lattice Riemann convergence, and the earlier persistence tail bounds the mass at large s. This joint law shows that horizon and drop ratio are not independent.

Archive parallels: the [Farey deletion barcode](https://github.com/eliottcassidy2000/translations/commit/5a4e4d51ea868227cc3b9cbefc6511138b421454) preserves literal ranges instead of only a mark; [finite Farey collar arithmetic](https://github.com/eliottcassidy2000/each-problem/commit/4e8f03fc9c3b3852a49336fe200d23d88a44100d) gives another sharp one-dimensional Möbius error; [two-band period counting](https://github.com/eliottcassidy2000/math/commit/f0159907df874dc469bbf4b0be8ddfd408a80eab) measures physical time before coarsening. The comparison is solely about the unweighted consecutive-speed Farey reference.
