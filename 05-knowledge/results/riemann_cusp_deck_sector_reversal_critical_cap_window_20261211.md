# The capped deck-sector reversal occurs inside the critical cusp window

The [critical cusp crossover](https://github.com/eliottcassidy2000/math/commit/368b0cdbde59f252446b23eccd36386656b6ff07) and [fixed-supercritical cap reversal](https://github.com/eliottcassidy2000/math/commit/9a8a1f582d40645451a7580c698c303564072ef5) give opposite winners on the ramified double cover. The switch has a sharp location. Its proof must rule out a linear combination of a full logarithmic pole and an almost-full pole doing better than either mode.

Use the [unitary-equivariant setup](riemann_cusp_mass_deck_equivariant_sectors_transport_20261211.md). At an orbit of n=d/e cusps write L=log(1/|u|), A=log L, and give each chosen collar the same weight c t^(-1-theta/A), t=log(1/r). Keep the weights off those collars uniformly tame. Fix theta real and let the common cap satisfy M/L->tau in (0,infinity). Let k be the least positive allowed inertia exponent and let I record whether inertia has an invariant vector. Define B(theta)=(1-exp(-theta))/theta, with B(0)=1. Then, for the normalized reciprocal evaluation,

    [2pi c n |u|² E_M^rho(u)]^(-1) / A
                -> min { exp(2k/tau) B(theta), 1/theta },

where the second branch is available only when theta>0 and I holds. Otherwise take just the first branch. The parameter c here is the coefficient in the upstairs cusp coordinate, and the formula treats all orbit collars together.

## Upper bound: either the constant term pays, or the entire inner collar does

Write omega=U(u)(du/u)^m, p=2/m, and let a=U(0). On these collars pole order bigger than m is never integrable, and a can be nonzero only when the full branch is available. The remainder V=U-a vanishes to order at least k. Fix a small epsilon>0 and compare ||a||^p to (1-epsilon)||U(u)||^p.

If the former is at least the latter, the angular integral of ||U||^p is at least ||a||^p at every radius, by subharmonicity. Integrating all the way to the cusp costs at least (1-epsilon) 2pi c n A/ theta times the point's normalized evaluation. This gives the full-pole branch after epsilon tends to zero.

In the other case, ||V(u)|| is at least (1-(1-epsilon)^(m/2))||U(u)||. For each outer log radius t<=L-sqrt(L), bound at the intermediate circle of log radius t+sqrt(L)/2. The maximum of ||V|| there is at least exp[k(L-t-sqrt(L)/2)]||V(u)|| by applying the maximum principle to V/u^k. Its maximum exceeds ||a|| by an exponentially large factor, uniformly in that collar. Therefore subtracting a changes the corresponding lower bound for the maximum of ||U|| only by 1+o(1). The Poisson kernel from the circle at t to that intermediate circle has maximum 1+o(1); hence the original angular mean at t bounds the intermediate maximum to the power p, up to 1+o(1). For m->infinity the factor (1-(1-epsilon)^(m/2))^p tends to one. Along bounded m the exponential factor already forces this branch's normalized evaluation to zero.

Integrate the collar lower bound, replacing m by M in the positive amplification exponent. After t=exp(A v), the mass divided by 2pi c n A and the target's normalized evaluation has lower limit at least

    integral_0^1 exp(-theta v) exp(2k/tau) dv
        = exp(2k/tau) B(theta).

Only the inner collar up to L-sqrt(L) was used. This argument gives a two-mode bound without assuming that the supporting slopes of the angular mean are discrete; a sum of the two modes may have intermediate slopes.

## Witnesses and the double-cover switch

The full branch is realized by a fixed equivariant section with nonzero invariant leading vector at the orbit and a fractional pole margin elsewhere. For the positive branch, choose a fixed equivariant section with leading exponent k, multiply by powers of a scalar invariant full-logarithmic-pole section at the orbit, and use degrees asymptotic to M. The Riemann–Roch and projection argument in the cited sector theorem constructs both witnesses. Off-orbit mass is uniformly bounded. In the positive branch the Laplace integral divided by A tends to B(theta): after t=exp(A v), the decay exp(-2k t/m) tends to one for v<1 and to zero for v>1. Powers of the normalized peak values contribute exp(-2k/tau). In the full branch the integral is A/theta+O(1).

For z=u² at a ramified cusp the sign sector has k=1 and no full branch, whereas the invariant sector has k=2 and the full branch for theta>0. Thus the sign/invariant evaluation ratio is exp(2/tau) at theta<=0 and, at theta>0, is

    min { exp(2/tau), exp(-2/tau)/(1-exp(-theta)) }.

The invariant sector switches its dominant mode at theta=-log(1-exp(-4/tau)). The equality between sign and invariant occurs only later, at the explicit reversal point

    theta_* = -log(1-exp(-2/tau)).

As theta->infinity the ratio tends to exp(-2/tau), matching the fixed-supercritical calculation, not the critical factor exp(2/tau). The formula is an analytic cusp comparison on fixed marked covers; there is no adelic, effective Roth, or absolute-shtuka descent conclusion.

Replay: 480 radial branch quadratures across caps, exponents and logarithmic radii; the relative error at A=300 is below 0.036 on the tested grid.
