# Biased Gilbreath parity is TV-distance one from every bounded-state generator

Start from [the rectangular cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/19ebdf74f91863464f995b5995dd963748ab6bea/abstract-concepts/gilbreath-rectangular-cut-directional-bias.md), [the exact dyadic parity channel](https://github.com/eliottcassidy2000/math/commit/1ab99d0cf03485bb18eaee25c9085c419e9a335f), and [the uniform conditional closed-gate obstruction](https://github.com/eliottcassidy2000/math/commit/1f43a16b1a2d0ad6e74a1b5a0446b1d2195345ec). Here the approximation target is the **unconditional generated process**, not forecasting after a selected history. In this direction we can get a strong converse without conditioning on any rare gate.

Let p=P(raw input odd) lie in (0,1) and p≠1/2. For dyadic m, the law of the first 2m cap-two Gilbreath outputs differs from the corresponding law of any hidden Markov model with at most D states at the middle cut by at least
```
  TV ≥ 1 − sqrt(D) · σ(p)^m,
  σ(p)^2 = [1 + sqrt(1 − 4p(1−p)(1−2p)^2)]/2 < 1.
```
This includes time-varying transitions and arbitrary initial hidden-state laws. In particular any generator with uniformly bounded state widths is at TV distance **one** from the infinite process, and the two path laws are mutually singular. The conclusion is independent of the divided-bit bias q. At fair parity the behavior really is different: the [rare-gate truncation](https://github.com/eliottcassidy2000/math/commit/4e03128b7c4802beb3cc2f77997bc436d16ca084) gives uniformly finite-state approximations to arbitrary total-variation accuracy.

## 1. Decode both blocks without moving information across the cut

Take the parity of each of the first 2m outputs. Independently invert the length-m unitriangular Pascal map on the first block and on the second. Because m is a power of two, Lucas's formula gives binom(m+i,j)≡binom(i,j) and binom(m+i,m+j)≡binom(i,j) mod 2 for 0≤i,j<m. Therefore the decoded blocks are U and U xor V, for U,V independent m-bit words whose coordinates are Bernoulli(p). The joint decoded law is a tensor product of m copies of a one-bit pair law P. The same separate transformations on any HMM output preserve conditional independence of the two blocks given the middle state. Its decoded law is a mixture Q=∑_(z=1)^D λ_z Q_z^left⊗Q_z^right.

## 2. Affinity tensorizes for square-root amplitudes

For probability laws on a finite set, define the square-root affinity A(R,S)=∑ sqrt(R S); then 1−TV(R,S)≤A(R,S) by bounding min(R,S) pointwise. Let K be the entrywise square-root matrix of the one-pair law, with row U and column U xor V. Explicitly,
```
      [ 1−p   sqrt(p(1−p)) ]
  K = [  p    sqrt(p(1−p)) ] .
```
It has squared Frobenius norm 1 and determinant (1−2p)sqrt(p(1−p)); its top singular value is σ above. In particular σ<1 for every strictly interior biased p. For any product law on the two length-m blocks, its affinity to the target is v^T K^(⊗m) w, where v,w are nonnegative unit vectors of square-root masses. This is ≤σ^m, even when each marginal has arbitrary dependencies among its own bits. The bound for one product is sharp in affinity because the leading singular vectors can be chosen nonnegative.

For a D-component mixture, sqrt(∑ λ_z x_z)≤∑ sqrt(λ_z x_z). Hence affinity is ≤σ^m∑sqrt(λ_z)≤sqrt(D)σ^m. The cut transformations only discard information from the original output prefix, so the stated TV lower bound follows by contraction of TV under maps. If a given finite-prefix error is ≤ε<1, the cut needs at least (1−ε)^2 σ^(−2m) states. If the widths stay bounded, the sup over dyadic-prefix TV distances is 1. Full-path TV is therefore 1 (equivalently the path laws are singular), not merely bounded below by a small positive constant.

No polynomial least-period argument, rare gate, selected history, or prime-randomness premise is involved. The decisive observable is the cross-cut dependence in the ordinary parity projection itself. The sharpness assertion above is for one product and the affinity, not for the whole D-state TV bound.
