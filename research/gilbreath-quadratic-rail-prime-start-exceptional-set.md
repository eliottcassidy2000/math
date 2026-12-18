# Almost every prime start has a much shorter quadratic corridor

The [pointwise short-interval obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/6037f6ba748e13f39c7ab0fb68cf88e944803ace/abstract-concepts/gilbreath-quadratic-consecutive-prime-prefix-short-interval-density.md) bounds every consecutive-prime run on a quadratic rail. Here we count exceptional **prime starts** rather than all integer translations. No periodicity is used.

Fix B>0 and bounds A0,W. Allow the sequence starting at p in [X,2X] to be p+Ai+Bi²+e_i with |A|≤A0, |e_i|≤W, e_0=0, and arbitrary switching. It must be strictly increasing and an initial segment of consecutive primes. All assertions below are simultaneous over the switching and A. For an integer L sufficiently large, a run of L+1 sites reaches beyond p+H where H=floor(BL²/2). So (p,p+H] has at most L primes. The transfer requires only this last inequality, not that the candidate sites have any particular residues.

* **Established unconditionally:** for every fixed ε>0 and D>0, at most O_{ε,D}(X/log^D X) prime starts admit length as large as X^{1/40+ε}. Apply [Jia’s 1996 lower bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa76/aa7613.pdf#page=1) at p; it gives ≫p^{1/20+δ}/log p primes in a window contained in (p,p+H], for δ<2ε. This count exceeds L (use a small δ with δ+1/20 greater than ε+1/40, or truncate to the smaller length first). The exceptional-set statement really is negligible even among primes, by choosing D>1.
* **With Li’s preprint theorem:** [Li, Primes in almost all short intervals III, Theorem 1.1](https://runbolicarey.com/assets/downloads/Primes_in_almost_all_short_intervals_III.pdf#page=2) gives the same conclusion with exponent 1/48+ε. To use its backward interval, take the fixed right endpoint n=p+h with h comparable to X^{1/24+δ} and larger than n^{1/24+δ} throughout the dyadic range. This lies in the rail span and the exceptional count is unchanged by the fixed translation. This is a preprint-based refinement, not needed for the published Jia bound.

## RH tail bound for prime starts

If L≫log X and H≤X/4, the number of exceptional prime starts is
```
O( X log²(X/H) / (H log H) ).
```
Thus, on RH, L=log^{3/2}X · f(X)/sqrt(log log X), with f(X)→∞, suffices to make the exceptional proportion among prime starts tend to zero (one may assume f grows slowly by truncating).

Indeed, every real y in [p,p+H/4] has (y,y+H/2] contained in the sparse window. Primes contribute O(L log X)=o(H) when L/log X→∞. Higher prime powers contribute O(H log X /sqrt X + log X log log X): for exponent j≥2 count at most O(H X^{1/j−1}+1) integers in the root interval and bound each von Mangoldt weight by O(log X/j). Consequently these y all have a fixed proportional deficiency in ψ. The [Selberg–Saffari–Vaughan mean-square bound on RH](https://link.springer.com/article/10.1007/s00209-024-03601-w) gives total deficient measure O(X log²(X/H)/H), using a bounded number of adjacent dyadic intervals if needed.

Partition starting positions into bins of length H/4. Choose one offending p from each occupied bin. The corresponding deficient intervals have bounded overlap, so there are at most O(X log²(X/H)/H²) occupied bins. Brun–Titchmarsh in each bin gives O(H/log H) prime starts, proving the tail. Without that final count the exceptional estimate loses a factor log H when restricted to prime starts.

None of the bounds restricts sparse exceptional translations on its own, and none restricts unrestricted prime difference triangles.
