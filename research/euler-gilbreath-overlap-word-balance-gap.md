# Retaining the whole overlap strengthens the geometric balance obstruction

In [Gauss's overlapping stride model](https://github.com/eliottcassidy2000/math/blob/1dd833c1d97874628679bfe35cfa761aecd55716/research/gauss-gilbreath-overlapping-stride-uniform-balance-gap.md), let W_j=(x_(mj),…,x_(mj+d−1)), and P=(1−q)Σ_(j≥0)q^j δ_(W_j), with 0<q<1. Write U_d for the uniform d-bit word law. When d>m, retaining the full overlap gives
```
TV(P,U_d) ≥ (1−q)/(1+q) · (1−2^(-(d−m))).
```
This improves the one-bit coefficient whenever the overlap has more than one bit.

More generally, for any integer ℓ≥1 with r=d−ℓm>0, let P_L, P_R be the projections to the first and last r bits. Then
```
P_L−q^ℓ P_R = (1−q) Σ_(j=0)^(ℓ−1) q^j δ_(first r bits of W_j).
```
Indeed the last r bits of W_j are the first r bits of W_(j+ℓ), so subtraction cancels the whole infinite tail. If V is the normalized initial-word law on the right, subtract the corresponding uniform identity and apply the triangle inequality in half-L1. Projection cannot increase TV, giving
```
TV(P,U_d) ≥ [(1−q^ℓ)/(1+q^ℓ)] TV(V,U_r).
```
In particular V has at most ℓ support points, so TV(V,U_r)≥max(0,1−ℓ/2^r). One can also use the exact weights: merging atoms cannot decrease the sum of positive excess against the uniform law below the value for distinct atoms, so a further explicit lower bound is
```
TV(V,U_r) ≥ Σ_(j=0)^(ℓ−1) max(0,(1−q)q^j/(1−q^ℓ)−2^(−r)).
```
To see that inequality, sum the positive excess over bins, using (a+b−c)_+≥(a−c)_++(b−c)_+ for a,b≥0 and c≥0. The best obstruction is the maximum over all admissible ℓ and the separate first full-window atom bound. For instance d=8,m=2 at q near 1, the ℓ=2 bound has first-order coefficient 7/8 in 1−q, while the ℓ=1 bound has coefficient 63/128. The computation concerns universal constraints on filtered tapes, not whether primes attain them.
