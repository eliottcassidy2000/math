# Overlap creates uneven splits at odd primes, at arbitrary width

The [isolated-channel formula](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md) forces an all-halves optimum on full odd channels. The [unique-absence cover](https://github.com/eliottcassidy2000/math/blob/0bcdbd6aa2253b18f4d628c03b38608647ab3634/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md) shows how one remainder can pay for several primes, but does not address full channels with no missing sites. When every channel is available at every site, overlap can still cause a strict uneven optimum at odd primes, for arbitrarily many sites.

## One separated site

Let r=pq, with odd primes p<q. At k−1 sites allow only remainder 1; at the final site allow only p and q. Here k≥3. These menus are the marked strata of the existing comparison LP. Write x for the mass log b/log log X at each shared site, and u,v for the final-site masses of q and p, respectively. Averaging over permutations of the shared sites preserves feasibility and cost. With a=1/(p−1), b=1/(q−1), the exact minimization is

```
minimize C(x)=(k−1)(r+1)x+(r+q)(a−x)_+ +(r+p)(b−x)_+,
subject to x≥a/2.
```

Indeed each shared pair forces x≥a/2 (which also meets the q requirement), and the separated-to-shared pairs impose u+x≥a and v+x≥b. At any fixed x it is optimal to choose the smallest feasible u and v.

For k≥4 the smallest slope is (k−3)r+k−1−p−q>0, using pq>p+q. Thus the unique minimizing *symmetric* x is a/2. For k=3 the slope on x<b is 2−p−q<0, while on b<x<a it is r+2−q>0, so x=max(a/2,b). These formulas give the exact optimum without assuming that an optimizer had equal site masses. Throughout, v<b/2: in particular v=0 whenever q−1≥2(p−1), even though the q-channel is present at all sites. Requiring at least half the degree-q load at the separated site strictly raises the optimum. If b≤a/2, an all-halves lower constraint at each site costs exactly (r+p)b/2 more since then every shared site already pays its q-half from its p-half.

At r=15, for example, x=u=1/4 and v=0 for all k≥3. The leading exponent is 4k+1, versus 4k+13/4 if every site has to pay at least half of both bills. In particular at k=3 the exponents are 13 and 61/4. The q-comparisons across the separated site are paid entirely by the other sites. Nothing is absent from the menu; the optimizer declines a present remainder. For bounded discard the underlying pair bounds give the resulting product inequality up to a power of log log X, for these fixed menus only.

## Generalization

For squarefree odd r with any number of prime divisors, put remainder 1 on k−1 sites and give the last site exactly the isolated remainders r/p, one for each p dividing r. Then the same symmetrization reduces the exact leading LP to minimizing

```
(k−1)(r+1)x + Σ_(p|r) (r+r/p) (1/(p−1)−x)_+
```

over x at least half the largest demand. The optimizer is at the boundary or a demand breakpoint: increase x precisely while the total cost of still-active separated channels exceeds the cost of increasing the common shared mass. This is an exact threshold on which channels drop out, rather than a claim that the arithmetic sites realize the LP optimizer. It does not close #935.
