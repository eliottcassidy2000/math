# Full Paley shift counts recover the marked ramp support

[Euler's autocovariance](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7859f86fbdc749c32bbdbc606b7c28/research/euler-gilbreath-paley-ramp-full-autocovariance.md) recovers translate overlaps, but cannot locate the support (translations share every overlap). The full named count vector does locate it, for **every odd prime**, with a two-term inverse.

Use nonsquare indicators b(u)=1 if u is a nonzero nonsquare and 0 otherwise. For a marked support A⊂F_p let a=|A|, let x be its indicator, and label y(t)=Σ_z x(z)b(z−t). The shift count for the ramp may use z+8s instead; relabel the known shift register t=−8s. Write B_(t,z)=b(z−t), k=(p−1)/2, and let subscript 0 subtract the coordinate average. Then a=Σ_t y(t)/k. The exact inverse is
```
p≡3 mod 4: x = (a/p)1 + [4/(p+1)] Bᵀ y₀.
p≡1 mod 4: x = (a/p)1 + [4/(p−1)] (B+I)y₀.
```

For p≡3 mod 4 the columns of B have squared norm k and distinct overlap (p−3)/4 by the quadratic character pair sum (or the Paley doubly regular tournament identity). Thus BᵀB is (p+1)I/4+(p−3)J/4, giving the first inverse on the zero-sum space. For p≡1 mod 4 the nonsquare adjacency is symmetric and its same pair sum gives B²=(p−1)I/4−B+(p−1)J/4. This gives the second inverse on zero-sum vectors. Constants are determined by B1=k1.

On centered Euclidean count perturbations the inverse norm is exactly 2/√(p+1) in the tournament case. In the graph case the two eigenvalues of B on the centered space are (−1±√p)/2, both present (the trace fixes equal multiplicities), so the inverse norm is 2/(√p−1). The constant component is independently divided by k. Thus the two kinds of wheel have the same exact injectivity but a slightly different noise amplification.

This reconstructs a marked finite set of ramp phases from its scalar wheel counts. It does not reconstruct a rational elliptic rank or establish that any count is realized by consecutive primes.
