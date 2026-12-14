# Dense-end correction for the Granville Poisson residue profile

In the [unmarked endpoint transition](https://github.com/eliottcassidy2000/math/commit/c4c53d0cb9ac8808e4dd9942c8487cd5ca07d3dd), let t be the intensity of the limiting Poisson process and F(t) its total-variation profile against uniform. The dense-end expansion is

    F(t) = [1/(2 pi^(3/4) sqrt(t))]
           * [1 + ((2/3 - 1/sqrt(2))/(24 sqrt(pi))) / t + o(1/t)].

In particular there is no absolute t^-1 term. This is an expansion of the limiting profile, not a uniform error estimate for the finite random model as its intensity grows.

Let phi be the standard Gaussian density and I_j=int phi(u)^j du=(2pi)^((1-j)/2)/sqrt(j). For S=t^−1 sum phi(u) over rate-t Poisson arrivals, normalize Z=(S−1)sqrt(t/I_2). Its centered characteristic exponent is
     
    t int [exp(i v phi(u)/sqrt(t I_2))−1−i v phi(u)/sqrt(t I_2)] du.

The linear term is removed; variance is one. Put c3=I_3/I_2^(3/2) and c4=I_4/I_2². The real characteristic function to order 1/t is exp(−v²/2) times 1+c4 v^4/(24t)−c3² v^6/(72t). The imaginary cubic does not directly contribute to mean absolute deviation; its square contributes at the same order as the fourth cumulant.

To justify integrating, use E|Z|=(2/pi)int_0^infty (1−Re E exp(i v Z))/v² dv, from the integral identity for |x|. Up to a cutoff t^(1/24), Taylor expansion of the exponent and exponential yields an integrated error O(t^−3/2) with Gaussian decay times a fixed polynomial having no singularity after division by v². From the cutoff to c sqrt(t), choose c small so that the cosine bound 1−cos(w)>=c' w² holds for all w=v phi(u)/sqrt(t I_2), giving an exp(−c'' v²) majorant for the characteristic function. For |v|>=c sqrt(t), its magnitude is at most exp(−c''' t) uniformly: restrict the real part of the exponent to u in [1,2], where phi is strictly monotone with nonzero derivative; the integral of 1−cos(s phi(u)) has a positive infimum for s bounded away from zero, by continuity and the Riemann–Lebesgue limit (or one integration by parts). When comparing to the Gaussian formula the constant 1 in the absolute-moment identity cancels. These tails are negligible.

Gaussian integration gives E|Z|=sqrt(2/pi)[1+(c3²−c4)/(24t)+o(1/t)]. Here c3²=2/(3 sqrt(pi)) and c4=1/sqrt(2pi). Multiplication by sqrt(I_2/t)/2 gives F. The sign is negative: skewness alone would give the wrong correction without also pricing the fourth cumulant.
