# The entire Paley ramp covariance is a translate-overlap trace

The [single-shift variance](https://github.com/eliottcassidy2000/math/blob/d70ad630b53008eb0d028c9ac5b1e61cd88b8b6c/research/shannon-gilbreath-joint-ramp-all-shifts-exact-classification.md) extends to every lag. Work over a prime field with p≡3 mod 4. Let A be the two-nonsquare set from the ramp (or any subset of F_p), a=|A|, C the nonzero nonsquares, and N(h)=#{x∈A:x+8h∈C}. Put b(t)=|A∩(A+8t)|. For a uniform h,
```
Cov(N(h),N(h+t)) = (p+1)/(4p) · [b(t)−a²/p].
```
So the covariance across named shifts preserves **all** of the ramp's overlap profile, although the variance alone knows only a. In particular for p≡3 mod 4, two sets of the same size have identical phase covariances exactly when their cyclic overlap counts agree. This is a finite-wheel relation.

For a fixed ordered pair x,y∈A in the raw second moment the two nonsquare tests are separated by y−x+8t. At zero separation the nonsquare intersection has size (p−1)/2; at any nonzero separation it has size (p−3)/4 by the [Paley intersection calculation](https://github.com/eliottcassidy2000/math/blob/d70ad630b53008eb0d028c9ac5b1e61cd88b8b6c/research/shannon-gilbreath-joint-ramp-all-shifts-exact-classification.md). Exactly b(t) pairs have zero separation. Dividing by p and subtracting the squared mean proves the identity. For p≡1 mod 4 the same calculation adds the shifted signed edge term
```
(1/(2p)) ∑_(x,y∈A) χ(y−x+8t),
```
where χ(0)=0. It is essential to shift the argument before taking the character.

There is also a composition rule: for any two named sets A,B, the analogous cross-covariance has the same formula with |A∩(B+8t)| and |A||B|/p instead (with N_B at h+t). Thus a common shift register compares the two templates directly, not merely their separate variances. This is precisely the [named comparison](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) from the tournament atlas. An integer replay checked the autocovariance at every lag for p=3,7,11,19,23,31. No distribution of actual prime starts or elliptic rational-rank claim is made.