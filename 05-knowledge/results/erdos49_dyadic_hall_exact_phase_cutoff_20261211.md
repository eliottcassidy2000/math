# Erdős #49: the exact smooth dyadic cutoff reaches the endpoint

This extends [Riemann's local Hall theorem](riemann_erdos49_small_cofactor_local_hall_capacity_20261211.md). Keep precisely the same non-dyadic cofactors, primes, and perfect powers. For a dyadic cofactor (d=2^K) admit (n=dq), (q>d) prime, once (log n ≥ L_K+1), where (L_K>K log 2) is the unique solution of

```
sum_{j=1}^K  2^(-j) L_K/(L_K-j log 2) = 1.
```

Then the strict chain maximum is still (π(N)+E(N)+O(1)), with (E) the isolated prime-square count of the preceding theorem. In particular, **the endpoint (d ≤ (log n)/log 4) is allowed**, and so is every dyadic (d) up to ((log n+log log n)/log 4-C) for some absolute (C). This is a cutoff for the smooth local-capacity argument, not a threshold for actual positive surplus.

## Phase calculation

Put (a = log 2, T=2^K, s_K=L_K/a). Each summand of the density ratio decreases strictly for (s>K), and the two endpoints give infinity and (1-1/T), so the root is unique. For fixed (s>K) the sum strictly increases with (K) while defined, so the cutoffs are ordered. The equation is

```
1/T = sum_{j=1}^K 2^(-j) j/(s_K-j).
```

Let (A_r = sum_{j ≤ K}2^{-j}j^r). Bounding the right side between (A_1/s_K) and (A_1/(s_K-K)) first gives (s_K=2T+O(K)). The geometric expansion now gives (s_K=T A_1+T A_2/s_K+T A_3/s_K^2+O(T/s_K^3)), using the bounded fourth moment and (K/s_K=o(1)). Here (T A_1=2T-K-2), (T A_2=6T-K^2-4K-6), and (A_3=26+O(K^3/T)). Substituting first yields (s_K=2T-K+1+O(K^2/T)), then

```
L_K = log(2) [2T-K+1 + (4-K^2-K)/(2T) + O(K^3/T^2)].
```

Thus the previous uniform density threshold understated the usable range by order (log log n) in **cofactor size**. The dyadic powers themselves remain discrete; the gain manifests near each threshold crossing.

## Transfer to distinct blockers

At an endpoint (X), use the old window ([X-h,X]), where (h=X/(10D^2)) and (D = floor(exp(η sqrt(log X)))). If any dyadic cofactor is allowed, let (K) be the greatest allowed exponent at (X); to overcount we can include all (2^j) for (j ≤ K) throughout the dyadic ratio block. Then (L_K+1 ≤ log X) and (log t ≥ L_K+1/2) on the whole window for sufficiently large (X). For the density ratio (F_K(L)=sum 2^{-j}L/(L-ja)), the (j=1) term alone gives (-F'_K(L) ≥ a/(2L^2)). Integrating from (L_K) to (log t) gives (F_K(log t) ≤1-a/[4(log X)^2]). The non-dyadic blocks keep their fixed gap. This leaves at least order (h/(log X)^3) prime capacity instead of the previous (h/(log X)^2). By [Tao's Lemma 1.6](https://arxiv.org/html/2309.02325v4), the summed prime-number-theorem error is smaller for the same sufficiently small η. The (O(sqrt(X) log X)) prior perfect-power reserves are smaller too. The identical greedy proof therefore works without any short-gap prime conjecture. For the simplifying log-plus-log log cutoff, use (2a d-log d+O(1)=L_K+1), monotone for (d ≥ 2), and substitute (d=(L+log L)/(2a)-C).

A small independent replay evaluated the roots for (4 ≤ K ≤ 20) by bisection on the stable right-hand equation. At (K=10), (L_K ≈1413.290848679); at (K=20), (L_K ≈1453621.826071721). These test the smooth calculation and do not test the prime conjecture.
