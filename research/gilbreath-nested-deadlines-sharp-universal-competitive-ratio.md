# The sharp universal ratio for irrevocable deadline insertion

The [nonlattice longest-gap construction](https://github.com/eliottcassidy2000/abstract-structures/blob/a58000dba4352cdb76e1ba1fc50cfc28e0c6e817/abstract-concepts/gilbreath-deadline-nested-nonlattice-insertion.md) gives limiting ratios approaching 3/[8(log 2)^3]. This is **the exact infimum of the limsup over all nested insertion strategies**, not just fixed-ratio splitting. The lower bound is deterministic: it allows arbitrary history dependence and arbitrary choices of gap and cut point. It does not assert the infimum is attained by one strategy.

Normalize the log interval to length 1, and after n gaps write c_n=Σl_i³ and H_n=−Σ l_i log l_i. A split of length l at proportions p,q has the exact increments
```
c_n−c_(n+1)=3pq l³,          H_(n+1)−H_n=l h(p),
h(p)=−p log p−q log q.
```
The cost of an entropy increment satisfies
```
c_n−c_(n+1) ≥ [3/(4(log 2)^3)]·(H_(n+1)−H_n)^3.
```
Indeed h(p)≤2 sqrt(pq) log 2, and (4pq)^(3/2)≤4pq. For a short proof of the entropy inequality, set x=|p−q|. The derivative of log(2)sqrt(1−x²)−h((1+x)/2) has the sign of sqrt(1−x²)atanh(x)/x−log 2. Under x=tanh u the first term is u/sinh u, strictly decreasing from 1 to 0. The difference therefore increases then decreases, with zero at both endpoints.

Let C=limsup n²c_n. The claim is trivial for infinite C. Otherwise Jensen in the length-weighted law gives H_n≥−(log c_n)/2, and H_n≤log n, so H_n=log n+O(1). Hölder with weights n² and 1/n gives, for ΔH_n=H_(n+1)−H_n,
```
Σ_(n≤N) n²(ΔH_n)^3 ≥ (H_(N+1)−H_1)^3/(Σ_(n≤N)1/n)^2
                    = log N+O(1).
```
Summation by parts gives
```
Σ_(n≤N) n²(c_n−c_(n+1))
  = c_1+Σ_(n=2)^N (2n−1)c_n−N²c_(N+1)
  ≤ 2(C+ε) log N+O_ε(1).
```
Combining them and sending ε→0 yields C≥3/[8(log 2)^3]. The nonlattice split ratios arbitrarily near one half supply the reverse infimum.

The [deadline kernel expansion](gilbreath-deadline-capacity-sharp-log-loss-and-monge.md) transfers this unchanged to the relative capacity deficit: a finite competitive ratio forces the largest gap to zero; the leading deficit is proportional to c_n, while the unrestricted equal-spacing cost is proportional to 1/n². The exact infimum is about 1.12604. This is a statement about maintaining a nested continuum grid, not a prime-gap estimate.
