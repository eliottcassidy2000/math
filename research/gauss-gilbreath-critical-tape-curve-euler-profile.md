# An explicit critical tape-count curve from Euler phases

In the [critical tape-count bounds](https://github.com/eliottcassidy2000/math/blob/2c3125ef074e938c56065ecb829b287b92d5d25f/research/gauss-gilbreath-critical-tape-bank-constant-bounds.md), let K∼cM/L and q=exp(−τ/L). Set b=τ/c, z=e^(−τ)b and H=z/(1−e^(−b)). The TV of the evenly spaced Euler-phase bank has the limit
```
V_Euler =
  1−e^(−τ)                              if H≤1,
  1−(1+log H−H e^(−b))/b                if H>1.
```
The universal reachable-suffix lower bound is
```
V_lower =
  1−e^(−τ)                              if z≤1,
  1−(1+log z)/b                         if z>1.
```
In the sparse part z>1 their difference is exactly
```
( z e^(−b)/(1−e^(−b)) + log(1−e^(−b)) )/b.
```
For fixed τ this difference is exponentially small as c decreases to zero. This does not identify the exact minimum inside the remaining strip.

For the proof, let t be an edge's age since the last selected phase when traversing the cycle. The phase intervals have lengths floor(M/K) or ceil(M/K). For a uniformly sampled edge, t/L therefore converges to a uniform x∈[0,1/c]. In computing the discounted mass on that edge, older visits are t plus sums of successive phase intervals. For any fixed number of intervals the scaled spacing converges uniformly to 1/c; the remaining terms are bounded by a uniform geometric series. Thus M times the late edge mass tends in law to H exp(−τx). Use that the overlap with U is the mean of this density clipped at one. Restoring the early jumps does not change the overlap limit: through L−floor(√L) they are supported on a common entrance cylinder union of vanishing uniform measure, and the early jumps after that time have total mass O(L^(-1/2)). Integrating the clipped exponential gives the stated result, since H e^(−b)<1. The lower curve is the optimized bound sup_(t≥0) [1−e^(−τ(1+t))−ct] from the preceding note. These are results for banks of arbitrary tapes, not prime realizations.
