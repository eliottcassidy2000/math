# The critical multiprime shell is a stack of simplex slices

The [simultaneous-approximation criterion](https://github.com/eliottcassidy2000/math/blob/783f339b819bc65c83ffdc3269b9ad9ebfe90964/research/gilbreath-multiprime-shell-exact-simultaneous-threshold.md) gives thin-shell uniformity on one side and empty shells on the other. At a simultaneous near-return, the intermediate regime has an explicit joint law. It extends the [two-prime depth/share resonance](littlewood-gilbreath-two-prime-shell-rational-resonance.md), but uses a congruence grid rather than the inverse of a continued fraction.

Divide every log height by the last prime's logarithm. The shell is `(T−H/q,T]` for positive integer exponents `n∈Z^d,m∈Z` and normalized height `α·n+m`. Allow the weights to vary for the theorem, converging to fixed positive α*. Assume integer vectors P and positive q satisfy
```
gcd(P_1,…,P_d,q)=1,   q/T→0,
T(qα−P)→η,           {qT}→r,
```
with fixed H>0. Let `Δ={x_i≥0 : α*·x≤1}`. For each integer j set `D_j(x)=r+j−η·x`. If no whole shelf lies on an endpoint (in particular if η≠0), then the empirical measure of (n/T, q(T−α·n−m)), divided by `T^d/q`, converges weakly to
```
sum over j  ∫_Δ  1_{0≤D_j(x)<H} δ_(x,D_j(x)) dx.
```
The formula supplies the count as its mass. It is allowed to have mass zero, in which case no conditional probability is asserted.

## Proof

For each point put `j=floor(qT)−P·n−qm`. Only boundedly many j can contribute, since x is in a bounded simplex and the drift coefficients converge. At a fixed j and n there is exactly one candidate m, integral precisely when `P·n = floor(qT)−j mod q`. Every complete side-q integer cube contains exactly q^(d−1) points of that residue class, by surjectivity of the primitive linear map. On the x grid these cubes have side q/T→0. The scaled depth is exactly `{qT}+j−T(qα−P)·x`, and positivity of m differs from the limiting simplex condition only near its boundary. Boxes meeting this boundary or the two depth hyperplanes have vanishing total volume. Each full or boundary cube has the same upper bound q^(d−1) on the marked count. Riemann sums for continuous tests now give the asserted measure. This proof explains why a coarse congruence grid can converge in total mass without losing its correlation with the exponents.

## Uniform histograms on a singular joint law

For a positive integer H, each x has exactly H legal j, apart from null boundaries. Thus the count has its predicted volume and the share is uniform on Δ. If `η·X mod 1` is uniform for uniform X∈Δ, then the depth is uniform on [0,H] as well. Despite these two histogram agreements, the mixed character is exact:
```
exp(2πi(D+η·X)) = exp(2πir).
```
With independent uniform depth this character instead has expectation zero.

An explicit family of cancelling drifts is obtained by choosing η so its values on the d+1 simplex vertices are 0,1,…,d in some order. Barycentric coordinates of a uniform simplex point are the spacings of d independent uniform points in [0,1]. Assigning the coefficients in this order makes the linear form equal in law to d minus the sum of those uniform points, by telescoping the spacings; its fractional part is uniform. This gives a full-dimensional share marginal even though the joint law sits on finitely many graphs.

For a reproducible varying-weight control take d=2, q=7, P=(13,22), H=1, integer T and `α=((91T+13),(154T+44))/(49T)`. Then `η=(13/7,44/7)`; its values are 0,1,2 at the simplex vertices. At T=2100 the exact integer count is 53,801 (leading volume 53,968.53), with ten equal depth bins containing `5381,5380,5377,5382,5380,5381,5377,5381,5381,5381`. To replay, for positive n_1,n_2 set R=49T²−(91T+13)n_1−(154T+44)n_2. Keep R≥49T and R mod (49T)<7T; the normalized depth is that remainder divided by 7T. The example uses moving weights to demonstrate the mechanism. The theorem applies to a fixed prime support if it has a subsequence with the stated near-return and direction; it does not establish that any specific prime support realizes the cancellation direction. No claim about actual prime runs follows.
