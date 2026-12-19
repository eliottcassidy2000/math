# Prime-truncated powerful tails put a Dickman density on the optimal face

Use the [general cover-face law](https://github.com/eliottcassidy2000/math/blob/307d8190d50653ac2e0690e879d6f61e105a9369/research/erdos367-935-general-cover-face-limit-and-leading-constant.md) for arbitrary fixed window constraints and finitely many powerful-part layers. Read only primes ≤Y in all coordinates, where log Y/log T→η∈(0,∞). Let F be the optimal cover face, J its active coordinates, and m_i the carrier exponent in coordinate i. The truncated Haar probability is asymptotic to the **untruncated** probability times
```
(1 / vol_d F) ∫_F ∏_(i∈J) ρ(u_i/(m_i η)) du,
```
where ρ is Dickman's function. Conditional normalized log shares on F have density proportional to the integrand, rather than uniform volume. A dimension-zero face uses its single value. The ratio is positive and at most one. If η≥max_(u∈F,i∈J) u_i/m_i, it is exactly one. This prices the truncated Haar event beyond [the common power exponent](https://github.com/eliottcassidy2000/math/blob/3a5d451da5d07516d840bfe31c72bbc6aa492d9d/research/erdos-powerful-prime-truncated-tail-same-cover-exponent.md).

## Proof

In the Euler inversion keep only factors for p≤Y, both in the carriers and the signed correction. The correction products converge to the full signed Euler measure in the same weighted absolute norm, since the removed local deviations are summable. The inactive carrier values can still be fixed first: each any fixed value is eventually Y-smooth, and the strictly lighter moment on inactive coordinates gives the same domination as in the untruncated proof.

On a compact piece of the relative interior of F and in a bounded normal range, the active carrier a_i^{m_i} has log equal to u_i log T+O(1). Hence log a_i/log Y approaches u_i/(m_i η), uniformly on that piece. The [uniform bounded-u smooth-number asymptotic of Dickman and de Bruijn](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf#page=1) gives Ψ(x,Y)∼xρ(log x/log Y). Taking the difference at the two endpoints of each fixed-width log cell, and partial summation against a_i^(-m_i), multiplies the untruncated carrier log density on that cell by ρ(u_i/(m_iη))+o(1). For fixed mesh width the relative position of the endpoints has bounded ratio and their difference is comparable to x; bounded-u uniformity and continuity of ρ make the error uniform. Normal translates shift log a_i only by a bounded amount and so do not enter the Dickman factor. Let mesh width go to zero after T→∞.

The normal and inactive sums are the same as in the full leading constant. The sole change is the displayed tangential factor. Tails and faces near the relative boundary can be discarded using the untruncated tube bound, since truncated carrier masses are smaller and the corrections have uniformly bounded weighted norm. The same argument with a continuous test function proves the biased face law.

## Finite interval consequences

For Y=X^β and T=X^γ, take η=β/γ. Apply [Gauss's truncated finite-box rate](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md): for smallest retained exponent r, the actual dyadic-interval sample has the same exact leading term if γτ < (r−1)(1−β)/r, where τ is the cost using coefficients 1−1/m_i. This extends the joint **truncated** asymptotic into a larger finite power range, not the untruncated asymptotic. It gives a lower bound on untruncated counts, but no pointwise bound on individual starts.
