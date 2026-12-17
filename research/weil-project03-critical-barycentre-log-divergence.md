# The critical spine barycentre diverges logarithmically as the window opens

Combine the [critical finite partition](https://github.com/eliottcassidy2000/math/blob/a89cf6d357dcb04741f14e5166cb755445d0a64c/research/weil-project03-shrinking-mark-rare-load-finite-partition.md) with the [infinite barycentre in the fixed-depth marked PD law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/577c9aa18aa62378486e6af98f4e1703e93ace36/sources/heraclitus-project03-large-total-spatially-marked-pd-law.md). Let d=2π² lim(xt). In the critical law, write T_i for the position in units of 2π²x and a_i for its mass, and set B_d=Σ a_i T_i. Then

    E B_d = 2 log d + 2γ − 4 + o(1)   (d→∞).

This is an iterated limit: first the threshold tends to infinity at specified d, then d grows. It is not an estimate uniform in a finite read-bank size.

For the exact expression, put Z=2d+d², κ=d²/Z, and f_d(a)=(1−e^(−da))/a−d e^(−da). Then

    E B_d = 2 f_d(1)/Z + 2∫₀¹ f_d(a)(1−κa) da.

Indeed T_i conditional on size a has the exponential law of rate a restricted to [0,d]. The conditional mean of aT_i is 1−da/(e^(da)−1). The one-point insertion formula for the exchangeable simplex densities gives mass intensity g_d(a)(1−κa) on the interior, and an atom g_d(1)/Z at one. To see the multiplier, insert a marked piece and sum over the remaining partition of total 1−a. Its unnormalized density is 2d+d²(1−a), by the same Laplace transform 1+2d/s+d²/s²; the zero-piece atom accounts for the atom at one. Multiplication by the conditional mean gives the formula.

Now ∫ f_d = ∫₀ᵈ(1−e^(−v))/v dv − (1−e^(−d)) = log d+γ−1+o(1). Also ∫ a f_d →1 (the two removed exponential integrals are each O(1/d)), κ→1, and the isolated atom term tends to zero. This proves the stated constant. The annuli in a contribute the logarithm through the 1/a integrand, even though total mass stays normalized to one. At the opposite end 0≤B_d≤d, and E B_d/d→1/2: the singleton partition has probability tending to one, and its truncated exponential on [0,d], divided by d, tends to the uniform law.

The total is an unweighted normalizer for masses, not a bound on the first positional moment. This extends the location result only in the limiting marked-spine model.
