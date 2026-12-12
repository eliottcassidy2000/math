# The moving critical-bias threshold for edge dropping

Use the [biased critical seam](euler_decagon_symmetric_critical_prefactor_crossover_20261212.md) and the [global symmetry reduction](kaczynski_decagon_critical_bias_full_log_shift_20261212.md). Fix b in (0,1), let t=sqrt(b) and beta=(1+b)/2, and make the direction magnitudes (beta+epsilon,b,b). The other two sampling probabilities are equal at any optimum: the centered binomial argument for fixed first share needs only their equal biases, not the exact value of the first bias.

Reuse x_c=2t/(1+3t), lambda(x)=b+(1-b)x, eta(x)=t+(beta-t)x, and L=lambda(x_c)=eta(x_c). Write theta=lambda'/L, phi=eta'/L and A=1/[2(theta-phi)], nu=theta*A. Let K be the uniform local-CLT overlap constant at x_c. The fixed-critical normalized profile
`g(z)=[exp(theta*z)-K exp(phi*z)]/2`
has unique minimizer z_* and g_*<0. Set u_*=-beta*g_*/x_c and kappa=theta*exp(theta*z_*)/[16(theta-phi)].

Choose the moving scale
`epsilon=u*m^(-nu-1)*(L/beta)^m;   a_m=L^m*m^(-nu).`
Then the optimum of (TV-beta^m)/a_m tends to min(0,g_*+u*x_c/beta). Below u_* the optimal first-edge share tends to x_c, above it it is exactly zero for all sufficiently large m, and at u_* the optimum still tends to x_c. More precisely the onset of exact edge dropping, in the scaled variable u, is
`u_* + (beta*kappa/x_c)*log²(m)/m + O(log(m)/m).`

## Proof

Under symmetric sampling, E A_2=E A_3=(beta+epsilon*x)^m and E A_1=lambda(x)^m. The overlap tilt uses eta_epsilon(x)=eta(x)+epsilon*x and the step law changes smoothly. The A_1-tilt separation is strict near x_c and remains so past it under this exponentially small perturbation. Thus the same decomposition applies: near x_c, TV equals (beta+epsilon*x)^m plus half lambda^m minus half the overlap, with relative exponential error in the latter two-term correction. On the scale a_m the first term differs from beta^m by u*x/beta+o(1), uniformly in x. The small change of eta and its prefactor has exponentially small relative effect.

Any fixed compact subset below x_c has negligible rare terms on this scale; this follows from the upper bound eta^m on the overlap and lambda^m on the added coefficient. Uniformly above x_c the positive term dominates and is much larger than a_m at any fixed separation from x_c. The fixed-critical profile controls the remaining neighborhood. Its unbounded rescaled coordinates on the left tend to zero correction and on the right are too costly, so a crossing-branch minimum has bounded z. This proves the displayed normalized optimum.

For the sharpened tie-break, at x=x_c-A*log(m)/m+z/m expand m log lambda and m log eta to second order. The local CLT relative error is O(1/m) uniformly near x_c: the tilted walk is lazy, symmetric and aperiodic with nonzero variance, and summing its Fourier Gaussian expansion against t^|k| absorbs the polynomial moments in k. At z_*, the coefficient of log²(m)/m from the difference of the two rare terms is
`-A²*[theta² exp(theta*z_*)-phi² K exp(phi*z_*)]/4 = -kappa.`
The identity theta exp(theta*z_*)=phi K exp(phi*z_*) supplies the sign. The u*x/beta term changes only at order log(m)/m. The strictly positive second derivative of g at z_* and the bounded derivative of the quadratic-log coefficient imply that optimizing in z changes this expansion only by O(log(m)/m). Thus the crossing-branch value, normalized by a_m, is
`g_*+u*x_c/beta-kappa*log²(m)/m+O(log(m)/m)`
uniformly for u near u_*.

The endpoint x=0 contributes only exponentially small normalized error. On a fixed interval 0<=x<=x_c-epsilon_0 and u in a fixed positive neighborhood of u_*, V is strictly increasing for large m. To see this, subtract (beta+epsilon*x)^m and write the residual as its Bernstein expectation over independent edge choices. Its conditional magnitude is bounded by (A_1+min(A_2,A_3))/2. Differentiating the product law replaces one draw by the difference between the first-edge draw and the fair split of the other two; the residual derivative is O(m*max(lambda,eta_epsilon)^(m-1)), exponentially smaller than the positive derivative of (beta+epsilon*x)^m. This leaves x=0 as the actual competitor. The comparison stays uniform near this critical window. For every fixed x, increasing the magnitude of the first bias increases the competing TV (all Fourier magnitudes are nondecreasing); the value at x=0 does not move. Therefore exact dropping has a single onset, with the expansion above obtained by equating the two uniform branch values.
