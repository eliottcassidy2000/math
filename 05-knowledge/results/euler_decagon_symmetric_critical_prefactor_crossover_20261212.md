# The optimal symmetric sampler at a biased critical seam

For the [biased decagon allocation law](euler_decagon_biased_seam_mixing_capacity_transition_20261212.md), let the three absolute orientation biases be (beta,b,b), with 0<b<1 and beta=(1+b)/2. This is the critical cost line. Restrict sampling probabilities to (x,(1-x)/2,(1-x)/2). The rate-minimizing set is 0<=x<=1/2, but the *exact* minimizer x_m of joint TV in this symmetric subfamily converges to
`x_c = 2 sqrt(b)/(1+3 sqrt(b))`.
It is positive even though setting x=0 attains the same leading Rényi prefactor as in [the fixed-critical asymptotic](kaczynski_decagon_mixing_optimal_renyi_prefactor_20261212.md). The distinction is exponentially below that prefactor.

Write t=sqrt(b), A_i for the absolute Fourier coefficients, and let
`lambda(x)=b+(1-b)x,`  `eta(x)=t+(beta-t)x.`
Then E A_1=lambda^m and E A_2=E A_3=beta^m. Also
`E min(A_2,A_3) = eta^m E_x t^{|S_m|}`,
where under the eta tilt the lazy symmetric walk S_m has step probabilities (1-x)t/(2eta) each for +/-1 and x beta/eta for zero. At any fixed x in (0,1), its local CLT gives
`E_x t^{|S_m|} = (K(x)+o(1))/sqrt(m),  K(x)=(1+t)/[(1-t)sqrt(2 pi sigma²(x))],  sigma²(x)=(1-x)t/eta(x).`
The estimate is uniform in compact subintervals of (0,1) by the aperiodic bounded-step Fourier proof of the local CLT.

At zero A_1 the conditional TV is max(A_2,A_3)/2, so its expectation is beta^m minus one half of the overlap. Adding A_1 increases TV by at most A_1/2. Under the A_1-tilted law, the logarithmic mean ratio A_1/A_2 per step is
`[x*(-log beta) - ((1-x)/2)*b*(-log b)]/lambda.`
It is positive at x_c, since -log beta > (1-b)/2 and -t log t < 1-t imply -log beta > -t(1+t)log(t)/2. It remains uniformly positive on [x_c-epsilon,1]. Large deviations there imply that the increase in the TV expectation is lambda^m/2 up to a relative exponentially small error: on the good set A_1 dominates both rival coefficients exponentially, and the bad set has exponentially small mass under this tilt.

Thus below the crossing of lambda and eta the TV decrement has base eta, strictly increasing with x. For any fixed epsilon, all x<=x_c-epsilon are beaten by a fixed interior point closer to x_c, using the uniform upper bound E min<=eta^m and the fixed-point local CLT. All x>=x_c+epsilon have positive correction for large m, since lambda then exceeds eta uniformly. This proves convergence to the crossing.

## Refined approach rate

Put L=lambda(x_c), Delta=lambda'-eta', theta=lambda'/L and phi=eta'/L, so 0<phi<theta. Near x_c the correction is
`TV-beta^m = lambda^m/2 - (K(x)+o(1))*eta^m/(2sqrt(m)) + O(rho^m)`
for some rho<L, shrinking the neighborhood if necessary. Substitute
`x=x_c-log(m)/(2m(theta-phi))+z/m.`
After division by L^m m^{-theta/[2(theta-phi)]}, the limiting profile is
`[exp(theta*z)-K(x_c)*exp(phi*z)]/2`
uniformly for bounded z. Its minimum has finite unique coordinate z_* = log(K(x_c)*phi/theta)/(theta-phi). Unbounded positive z cannot minimize (the positive term dominates), whereas unbounded negative z cannot match the fixed negative value of the profile at z_*. This localization uses the uniform overlap estimate and the positivity of eta', so it also covers scales where the linearized exponent is not uniform. Therefore
`x_m=x_c-(L/(2 Delta))*log(m)/m+z_*/m+o(1/m).`

This statement is for symmetric sampling and fixed b>0. Taking b=0 first instead gives [the exactly fair-pair endpoint](euler_decagon_biased_seam_mixing_capacity_transition_20261212.md).
