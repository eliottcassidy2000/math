# Polynomially many endpoint sensors buy their full precision gain

December 10, 2026. [The fixed endpoint allocation formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796895371100549) and [balanced endpoint design](dickman_noisy_arrow_optimal_endpoint_design_20261210.md) leave open the joint small-gap/many-sensor limit. For repeated uniform sensors at both endpoints, the exact effective precision is ε/N even if N grows polynomially as d shrinks.

Let the endpoints be 0 and Sd. Use m left and n right independent uniform [−ε,ε] noises, where N=m+n→∞, m/N→r∈(0,1), ε=d^A with A>1, and N≤d^(−B) for a fixed B. For fixed odds tilt θ, the equal-prior arrow error satisfies
    e(d) ~ [cθ/(2θ S^θ)] E|L₁/r−L₂/(1−r)|^θ · (ε/(dN))^θ,
where L₁,L₂ are independent symmetric unit-scale Laplace variables and cθ=θ E[(1+X)^(-θ)]. With the balanced split the prefactor becomes
    cθ 2^(θ−2) Γ(θ+1)(θ+2) / (θ S^θ).
This is a simultaneous limit, not an interchange of two fixed-sensor answers.

## Effective observations are interval midpoints and radii

At each endpoint the uniforms' extrema are sufficient: if the observed minimum and maximum are minY,maxY, the likelihood is constant on the feasible latent interval [maxY−ε,minY+ε]. Let its midpoint and half-width be C_i and a R_i, with a=ε/N. Relative to the true level, write C_i=x_i+a M_i. For a group of k sensors define
    U=N(1+min noise/ε),    V=N(1−max noise/ε).
Then M=(U−V)/2 and R=(U+V)/2. If k/N→r_i, the joint survival function is (1−(u+v)/(2N))^k, so U,V converge to independent exponentials of rate r_i/2, with locally convergent bounded densities and uniform exponential tails. Thus M converges to a symmetric Laplace of scale 1/r_i; conditional on R, the density of M is uniform on [−R,R]. The last assertion also holds exactly at finite N, since the joint density of U,V depends only on their sum.

On a no-jump trajectory, write the true left height as x. The right is e^(−Sd)x for the forward hypothesis and e^(Sd)x for the reverse, with the reverse density for the left height equal to the scaled stationary density. Rescale the measured centers by
    w=d C_left/a,    z=(C_right−C_left)/a,
retaining both radii. The near-zero stationary density is exactly cθ x^(θ−1). Writing v=M_left gives x=(a/d)(w−dv), and the coordinate change contributes the factor a/d. On compacts with w>0, the two joint densities after division by (a/d)^θ converge to cθ w^(θ−1) times the convolution of the conditional midrange laws, shifted by ∓S w, with the limiting radius densities. The reverse density's prefactor tends to the same cθ. This convergence follows directly by a one-dimensional integral in v over [−R_left,R_left]; outside the feasible radii and difference range the densities are zero.

For uniformity, common no-jump support requires w≤C(R_left+R_right), by adding the opposite affine constraints between the two feasible endpoint intervals. Conditional on the radii, the true height needed there is at most C(a/d)(R_left+R_right); its probability divided by (a/d)^θ is bounded by a constant times their sum to power θ. Exponential tails therefore remove large radii uniformly. On bounded radii, the range w≤η contributes O((η+d)^θ) under the same near-zero law. These estimates justify integration of the limiting minimum of the two densities. When at least one explanation has a jump, combining its positive innovation with the other's nonnegative innovation forces heights ≳1/d even with the original noise ε. Its exponentially small tail is negligible compared with (a/d)^θ because both ε and N are polynomial.

## Conditional decision and the limiting coefficient

Conditional on the two radii, the difference of the two centered midranges has a symmetric unimodal density (the convolution of two uniform densities). Hence comparing its translates by ±S w is equivalent to using the sign of z, independently of the radii. Integrating its wrong-sign probability against cθ w^(θ−1) yields
    (cθ/(2θ S^θ)) E |M_right−M_left|^θ.
In the limit these midranges are the independent rescaled Laplace variables above. At balance, L₁−L₂ has symmetric density (1+|x|)exp(−|x|)/4, so E|L₁−L₂|^θ=Γ(θ+1)(θ+2)/2. This gives the displayed balanced prefactor.

Thus extra sensors improve the polynomial precision exponent if their count itself grows polynomially, but the critical mistake mechanism is still the near-zero no-jump height rather than a Pell or other exact-clock high-height obstruction.
