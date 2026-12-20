# An off-center slit in the smooth staircase window

Fix −1<c<1 and remove (c−ε,c+ε) from [−1,1]. Write M_ε for the sharp mass of the smooth profile (the solution of |D|g=1 supported on the remaining window), so the optimal mean-to-noise ratio is sqrt(2π M_ε). The [interval period rule](https://github.com/eliottcassidy2000/math/blob/5e3c4a1a5882de5127553076629fff33c8f645db/research/erdos-gilbreath-smooth-multiwindow-hyperelliptic-period-rule.md) gives an explicit small-gap asymptotic, including the position-dependent cutoff:

    π/2 − M_ε
      = π(1−c²) / log(4(1−c²)/ε) + o_c(log(1/ε)^−2).

In particular the leading toll is proportional to the **square** of the original semicircle height at the missing spot, not its height or the length of the slit. At c=0 the expression agrees with the symmetric gap. The statement holds with c fixed, not for c approaching an endpoint with ε.

## Period and mass

Put S(z)=sqrt((z²−1)((z−c)²−ε²)) with S~z². At infinity,

    S(z)=z²−cz−(1+ε²)/2+O(1/z).

The monic period polynomial therefore is P(z)=z(z−c)−d: the linear coefficient is fixed by the zero 1/z coefficient of 1−P/S. The right-interval period gives d=N_ε/D_ε, where

    N_ε = ∫_(c+ε)^1 x(x−c) dx/[sqrt(1−x²) sqrt((x−c)²−ε²)],
    D_ε = ∫_(c+ε)^1 dx/[sqrt(1−x²) sqrt((x−c)²−ε²)].

The formula for the optimal mass is M_ε=π((1+ε²)/2−d). By setting u=x−c, comparing u/sqrt(u²−ε²) with 1 on u≥ε, and splitting at a fixed positive fraction of 1−c, one obtains N_ε=∫_c^1 x dx/sqrt(1−x²)+O_c(ε)=sqrt(1−c²)+O_c(ε). On the near part the numerator weight x/sqrt(1−x²) is bounded, and the integral of the kernel excess is O(ε); on the far part the kernel excess is O_c(ε²) and the endpoint weight is integrable.

## Exact scale inside the logarithm

Let h=sqrt(1−c²). First replace sqrt((x−c)²−ε²) by x−c in D_ε. Under t=sqrt((1−x)/(1+x)) the resulting integral is

    h^−1 log((t_c+t_(c+ε))/(t_c−t_(c+ε)))
      = h^−1 log(2(1−c²)/ε)+o_c(1),

since t'_c=−t_c/(1−c²).

Restoring the square-root denominator adds h^−1 log 2+o_c(1). To see this, subtract the constant value h^−1 from the smooth weight (1−x²)^−1/2 near c. The residual is O_c(x−c) there, against which the integral of the difference of the two kernels tends to zero; away from c the difference is O_c(ε²) and the endpoint singularity is integrable. For the constant weight the kernel integrals are arcosh((1−c)/ε) and log((1−c)/ε), whose difference tends to log 2. Hence D_ε=h^−1(log(4h²/ε)+o_c(1)), giving the claimed second-logarithmic precision. This only optimizes smooth mean shift relative to noise; it does not optimize adaptive TV or say anything about actual prime adjacency.
