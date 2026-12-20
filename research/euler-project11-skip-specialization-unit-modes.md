# Exact specialization on arbitrary unit modes

The [skip-link example](https://github.com/eliottcassidy2000/math/blob/e61f98691dd17b78f14e6a87a74f810f69e908be/research/project11-skip-links-invisible-to-all-marked-lift-stages.md) reads missing extension data by specializing the integral matrix at T=1. More generally each p-adic unit u gives an exact named mode. If M is the integral presentation cokernel killed by p^m, and C its ordinary derived dual, then

    C[F−u] ≅ Hom_(Z/p^m)(M/(T−u)M, ⊕_(primitive rays) Z/p^m).

Indeed an F−u-fixed functional factors through M/(T−u)M. On E_m the F−u-fixed coefficients are exactly the finitely supported families of u^j times a per-ray initial value: the proof is the unit recurrence, or multiply coordinates by u^(−j) to reduce to fixed rays. Thus the specialization is intrinsic before duality; choices of basis merely present the quotient.

In the size-three chain with diagonal p, adjacent links T−1, and skip g_m(T)=(T−1)^m, m≥1, all liftable submodules and the literal T=1 specialization agree. Yet the u-mode for u=1+p^a, a≥1, detects a difference between skip 1 and the vanishing skips: the former has one unit entry and specializes to p-local exponents (0,1,2), whereas for g_m every entry is divisible by p. In the latter case after dividing by p at u=1+p^a, the remaining upper triangular matrix has diagonal 1 and is invertible, so its exponents are (1,1,1). Thus even many same-grade diagnostics must be kept distinct: a marked lift tower and a single specialized mode need not determine the linked presentation.

A narrower distinction among positive powers is invisible to all unit specializations in this size-three setup: for m,m'≥1, if u≠1 mod p then T−1 specializes to a unit and the exponents are (0,0,3) for both; if u≡1 mod p then the preceding diagonal-p argument gives (1,1,1) for both. This is not a claim that those full presentations are different. It shows the unit-mode test itself does not read the order of the chosen vanishing skip in that family. Ordinary coefficient-shift model only.
