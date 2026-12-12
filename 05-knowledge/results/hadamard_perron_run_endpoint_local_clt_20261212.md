# Endpoint-resolved local Gaussian law for exact integer run profiles

Combine [the joint traffic Gaussian](https://github.com/eliottcassidy2000/math/commit/0800f596ec726cb965ca1071332a8506ecc4df31) with [the finite last-exit count and full lattice](./hadamard_perron_run_exact_traffic_endpoint_lattice_20261212.md). With a fixed strongly connected quotient, fixed read lengths 1 through L, and class proportions staying in a compact interior simplex, the Gaussian is valid pointwise on the actual profile lattice, even for periodic quotients. Its relative asymptotic is uniform on any window of radius o(N^(2/3)) in unscaled counts.

Fix endpoints a,b. Record m=|E|−r+1 free edge counts (omit a spanning tree) and the rL read length counts; write X for the integer vector of dimension d=m+rL. Let ξ be the limiting tilted profile in densities, evaluated at the actual proportions p_i=k_i/N. Write y=(x−Nξ)/√N. For every lattice point x in the stated window,
```
Pr(X=x | a,b) = (2πN)^(-d/2) sqrt(det G) exp(−yᵀGy/2)(1+o(1)),
```
where G is the negative Hessian of partial-flow entropy in these lattice coordinates, equivalently the inverse covariance. There is no periodic or tree-coordinate determinant factor.

## Smooth local weight from the exact count

Given a nearby partial profile, subtract the number and total length of already-read slots from each class. The remaining R slots and their total K are order N, with mean K/R strictly inside (L+1,∞). For S_L(z)=Σ_(l>L) z^l/l!, the tail coefficient at total K is uniformly
```
[z^K] S_L(z)^R = S_L(u)^R u^(−K) / sqrt(2π R σ²) · (1+o(1)),
```
where u solves mean K/R for the distribution u^l/(l! S_L(u)), and σ² is its variance. This is the lattice Fourier local limit at its own mean: expand at phase zero and use strict triangle inequality away from zero, since the positive probabilities use every integer ≥L+1. The parameters stay in a compact subset of positive u.

Insert this into the exact last-exit count and apply Stirling to its factorial factors. The last-exit determinant has a positive leading homogeneous part (degree r−1). After taking out the common class factorials, the result is exp(N f(ζ)) times one smooth positive prefactor and an N-power independent of the profile. The function f is the tilted-flow entropy maximized over unread tails; the optimizing tails are the locally tilted distributions just described. Endpoint divergences perturb the balanced densities by O(1/N) smoothly, so their O(1) contribution to log count varies by o(1) throughout the window. Prefactor ratios are likewise 1+o(1).

The Hessian at the maximum is negative definite: zero second variation in the two conditional relative entropies would require all outgoing traffic laws and all full run-length laws unchanged to first order. Fixed class totals then force every visit mass unchanged, hence the entire variation zero. Smooth completion by the tail optimization preserves this argument. The cubic Taylor remainder in the log count is o(1) precisely throughout |x−Nξ|=o(N^(2/3)). Thus all local weights are one common scalar times exp(−yᵀGy/2)(1+o(1)).

## Fix the scalar

The ordinary weak tilted Gaussian still holds for a fixed pair a,b: keep the corresponding entry of the resolvent instead of summing all entries. Its positive Perron residue changes the numerator, not the pole or Hessian. Sum the local weights over any fixed small box in y-coordinates. The full lattice means this is an ordinary Riemann sum, and the endpoint-conditioned weak Gaussian gives the limit of the same box mass. Comparing determines the scalar as (2πN)^(-d/2) sqrt(det G), also valid on the larger relative window. The unconditional endpoint probability is (E_a h_a/Σ E_i h_i)·(ℓ_b/Σ ℓ_i) from the same residue.

The point-probability statement retains the exact traffic coordinates and endpoint lattice; the Gaussian weak law alone does not give it.
