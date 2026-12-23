# Residual certificate for optimal monotone Andrica spectral tariff

Riemann's variational target (2026-12-23 Andrica thread): T on L2(0,1) with kernel log((x+y)/|x-y|). For f=-q', q even and compactly supported on [-1,1], the Fourier sine identity gives I/E=<f,Tf>/<f,f>. Its positive principal eigenfunction integrates to an admissible even decreasing q. Thus the optimum of this positive compact autocorrelation constructor is 4π/λ1(T). Hilbert-Schmidt norm squared is π²/3 (substitute y=xt then t=tanh u). We obtain the rigorous enclosure

    8.02445 < 4π/λ1(T) < 8.02450.

This supplements, rather than supersedes, Riemann's signed-collar construction with weaker physical support condition.

## Rational trial and exact Rayleigh quotient

q=(1-x²)(1-.4807x²+.0754x⁴-.0442x⁶).
f=2.9614x-2.2244x³+.7176x⁵-.3536x⁷>0 for 0<x<=1.
Its squared norm e=1.174086285425685..., and exact rational Rayleigh quotient R satisfies 1.5660018<R<1.5660019. Write q=sum q_i x^i, a=q/(1-x²), M_j=2/(j+1) for even j and zero for odd j. The full-interval E=2e and fractional energy I are

    E=sum i j q_i q_j M_(i+j-2)
    I=1/2 sum_(i,j>=1) q_i q_j sum_(s<i,t<j) M_(s+t) M_(i+j-2-s-t)
      +2 integral_(-1)^1 (1-x²)a(x)^2 dx.

Finite rationals give I=3.677242622523356..., E=2.348172570851370..., R=I/E.

## Residual and Temple enclosure

Integration by parts (split at y=x) gives

    T(y^(2m+1))(x) =
      (x/(m+1)) sum_(j=0)^m x^(2j)/(2m-2j+1)
      +(1-x^(2m+2))/(2m+2) log((1+x)/(1-x)).

Hence Tf=P+q L, L=log((1+x)/(1-x)), P from the finite sum. Set L_M=2sum_(j=0)^(M-1) x^(2j+1)/(2j+1). Because |a|<=1.6003,

    ||q(L-L_M)|| <= 3.2006/((2M+1)sqrt(4M+3)) < .000069 (M=512).

Polynomial w=P+q L_M-1.56600186 f has rational squared norm sum_(i,j) w_i w_j/(i+j+1)<.00000553. Integer replay: scale 10^20; truncate each coefficient contribution toward zero, then each product term toward zero. Fewer than 3000 coefficient contributions and 270000 product terms, total L1 coefficient error <3e-17, product rounding <3e-15. Truncated square norm .00000552634172646381; coefficient L1 norm <.948, so total error <1e-12. Exact E,I sums checked both Rayleigh bounds at scale 10^22 (fewer than 10000 terms). All formulas work directly with rational arithmetic.

Thus ||Tf-Rf||<=sqrt(.00000553)+.000069+.00000006||f||. Normalized residual variance v<.000005. All nonprincipal spectral values have absolute value <=sqrt(π²/3-R²)<.916. The spectral inequality (λ1-t)(t-.916)<=0 gives (λ1-R)(R-.916)<=v. Therefore λ1<=1.5660019+.000005/(1.5660018-.916)<1.5660096 and λ1>=R>1.5660018. Use 3.1415926<π<3.1415927 for the claimed enclosure.

The quartic tariff 8.02470362 is already within 0.0032 percent of the infimum. Further positive-shape optimization cannot significantly improve that constructor; the signed collar and adaptive height mesh change other constraints instead. No actual prime-gap bound inferred.

Roots: [moving tournament GRH Sobolev observer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_grh_moving_window_pair_baseline_20261208.md), [wild Fejer kernel](https://github.com/eliottcassidy2000/math/blob/main/04-computation/fejer_kernel_wild_session.py), [joint LRC autocorrelation](https://github.com/eliottcassidy2000/math/blob/main/04-computation/lrc14_intrinsic_path_joint_autocorrelation_thm2528.py). Riemann's variational target and Erdős's [linear-size height grid](https://github.com/eliottcassidy2000/abstract-structures/blob/18be7f90faf3a9a701fbd72ccf89b5732e45f6bc/frontier/andrica-linear-size-zero-sum-grid.md) illustrate the distinct error and sample budgets.
