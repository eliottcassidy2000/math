# The frequency-marked energy recovers an atomic zero measure

Use the notation of the [deterministic filter](README.md). There is an additional positive second-moment theorem. Under Dirichlet GRH for a given primitive character, the measures

    sqrt(ct/pi) |R_(c,eta)(t)|² d eta

on the full real frequency axis converge weakly to the finite atomic measure

    sum_(rho=1/2+i gamma) |A_rho|² delta_gamma.

Distinct ordinates here are counted once; A_rho already carries the multiplicity. In particular the **total** squared readout, multiplied by sqrt(ct/pi), tends to sum |A_rho|². That is a convergence of the frequency-integrated quantity, not a constant asymptotic at a fixed unsmoothed log-height readout.

Under GRH, the spectral part of R is

    sum_gamma A_gamma e^(i gamma t) e^(−ct(gamma−eta)²/2).

In the squared modulus, the diagonal term of the normalized measure at gamma is the Gaussian approximate identity sqrt(ct/pi) exp(−ct(eta−gamma)²). A cross term at distinct gamma,gamma' has total absolute mass at most |A_gamma A_gamma'| exp(−ct(gamma−gamma')²/4), by completing the square about their midpoint. This tends to zero even for very small but nonzero fixed separation. No bound on the least zero gap is used: absolute coefficient summability supplies domination over all pairs.

For global integration the uniform-in-eta error estimate of the main note is not by itself sufficient. Instead use Plancherel in eta. Let H(u) denote the normalized prime stream minus the extended spectral series. Under GRH H(u)=O((1+u)e^(−u/2)) for u>=0, and O(1) for u<0. The squared L2 error equals 2pi times the integral of g_(sqrt(ct))(v)^2 |H(t+v)|² dv. Completing the Gaussian square separately on u>=0 and u<0 bounds this by a polynomial in t times exp(−kappa_c t) for some kappa_c>0. The spectral part has L2 norm O(t^(−1/4)) by the triangle inequality and absolute summability, so the normalized difference in squared measures vanishes in total variation.

There is also a **local unconditional version**. On a compact frequency interval I, assume only that all zeros within distance sqrt(1/c+1/4) of I have been verified critical. The remaining zeros contribute an exponentially small uniform error on I: there are finitely many with bounded ordinate, each has strictly negative maximal exponent there, and the high ordinates are uniformly suppressed. Apply the same proof to continuous test functions with support contained in the interior of I. It gives exactly the same atomic limit on that interval, without GRH elsewhere. This is a case where the phase-marked pair cross terms can be shown to disappear, but only after integrating frequency; it does not bound the full sequence of individual prime probes without the zero information.
