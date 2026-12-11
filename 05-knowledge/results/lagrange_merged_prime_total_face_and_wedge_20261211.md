# The merged prime front has a universal total-score face

Riemann's [bivariate local limit](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md) treats two separate quotas, giving two microscopic exponential excesses. Pooling the two quotas into their saddle-weighted sum changes the dimension of the rare boundary. On actual primes, the total has a single exponential excess, the remaining budget has a Gaussian fluctuation, and the total-score prefactor does not depend on the amount of front overlap.

Use the [merged prime setting](riemann_mixed_prime_tail_merged_three_state_interface_20261211.md): primes p in [X,2X], p=5 mod 8, competing base-2 failure and opposite eligibility budgets V=(F,R). Let z grow with z=o(log log X), take t=(z+z_F,z), and suppose (1-z_F/z)log z tends to finite lambda>=0 with z_F<=z. Put K=the model log moment, m=its exact tilted mean, and define

    Y_i = t_i (V_i-m_i),   U=Y_F+Y_R,   W=Y_R/sqrt(z).

Then, with J as below,

    Prob_X(U>=0) ~ exp(K(t)-t·m)/sqrt(4 pi z);
    Law_X((U,W) | U>=0) -> Exp(1) independent of N(0,2J).

The use of the exact model mean and exact tilt coefficients matters. This is not a replacement of the tilted event by one centered at leading-order approximations.

## A boundary identity for three or four states

For softmax states j of slopes s_j and weights c_j>0, let p_j(u) be proportional to c_j exp(-s_j u). Write S for the random slope and I_j for its state indicator. The identities are exact:

    p'_j(u)=-Cov_u(I_j,S),    (E_u S)'=-Var_u(S).

If the lowest and highest slopes are unique, integration over the entire line gives zero for Cov(I_j,S) for every interior state, and an integrated Var(S) of exactly s_max-s_min. The integrated endpoint covariances are -1 and +1 for the bottom and top states respectively. Thus for four mutually exclusive levels of slopes 0,1,2,3, the variance integral is 3 and the two interior indicators each decouple from the slope in the integrated Gaussian covariance. This four-channel identity is algebraic, not an assertion of a corresponding four-mark arithmetic transfer.

For our three slopes 0,1,2, the states are empty, R, F. Let a=exp(-lambda), and J=integral p_F p_R ds. The softmax identity gives

    integral p_R(1-p_R) ds = 2J,
    integral 4p_F(1-p_F) ds = 2+2J.

Therefore the limiting normal covariance for (Y_F,Y_R)/sqrt(z) is ((2+2J,-2J),(-2J,2J)). Changing coordinates to (U/sqrt(z),W) makes it exactly diagonal with entries 2 and 2J for *every* finite lambda. The original budgets are not independent. The cancellation is special to counting the score with its saddle weights.

For an explicit J, write Q=1+x+a x², x=exp(-s), and L=integral_0^infty dx/Q. Substitution gives J=integral_0^infty a x² dx/Q². Integrating the derivative of x/Q shows J=integral dx/Q²; integrating the derivative of 1/Q then gives L=2J+(1-J)/(2a). Hence

    J=(2aL-1)/(4a-1) when a!=1/4, and J=2/3 when a=1/4.
    L=2 atan(sqrt(4a-1))/sqrt(4a-1) when a>1/4;
    L=2 when a=1/4;
    L=log((1+sqrt(1-4a))/(1-sqrt(1-4a)))/sqrt(1-4a) when a<1/4.

In particular J=4pi/(9sqrt(3))-1/3 at lambda=0. Midpoint replay used 1,600,000 points across eight overlaps, checking both covariance identities and the closed forms with absolute discrepancy below 1.4e-12.

## Mixed-scale local limit and transfer

Use the arithmetic tilt proportional to exp(t·V). The paired-band damping and compact-frequency transfer in Riemann's bivariate proof apply to Y. Consider the characteristic function of (U,W) at Fourier variables (r,h). Its Y-frequencies are (r,r+h/sqrt(z)). On any fixed compact (r,h) box, the small-frequency bound from that proof gives exp(-c z r²) when |r|<=c_0/(2log z) and z is large. Outside that strip use the compact annulus damping; throughout, the arithmetic transfer has a super-polynomially small additive error in z. The analogous statements hold with h=0.

For Schwartz tests with compact Fourier support, substitute r=k/sqrt(z) in Fourier inversion. The arithmetic tilted CLT and the diagonal covariance above give limiting characteristic kernel exp(-k²-Jh²). The damping makes dominated convergence valid for the k-integral. It follows that

    sqrt(z) Law_t(U,W) -> [du/sqrt(4pi)] N(0,2J)(dw)  vaguely.

Taking the scalar Fourier argument separately gives sqrt(z) Law_t(U) -> du/sqrt(4pi) vaguely. For the extension from bandlimited tests, a translated squared-sinc majorant on the scalar U coordinate bounds sqrt(z) Prob_t(U in any unit interval) uniformly. The same bound majorizes each unit square in (U,W); compact smooth tests are approximated by smooth Fourier cutoff in Schwartz norms, so the approximation errors sum against this bound. For compact U-windows, matching the total masses from the scalar limit and the W-marginal of the mixed limit shows no mass can escape in W. Multiplying by exp(-U) and restricting to U>=0 is now legitimate: interval bounds give a summable tail in U, and the limiting boundary U=0 has zero measure. Undoing the tilt proves both claims.

## A slanted second quota

For fixed b real and kappa>=0, add the constraint W>=b+kappa U. If G has law N(0,sigma²), sigma²=2J, the multiplier relative to the pooled hard event is exactly the limit

    M(b,kappa) = integral_0^infty exp(-u) Prob(G>=b+kappa u) du.

It is the survival probability under the independent Exp-Gaussian limit. The limiting overshoot and budget on the wedge are the same independent pair *conditioned on that wedge*, generally no longer independent. For kappa=0 the multiplier is the normal upper tail at b/sigma. For kappa>0, integrating first in u yields

    M = Phi_bar(b/sigma)
        - exp(b/kappa + sigma²/(2 kappa²))
          Phi_bar(b/sigma + sigma/kappa).

As kappa tends to infinity after the prime limit, kappa M tends to E[(G-b)_+]. In that sequential limit the rescaled excess r=kappa U has density proportional to Prob(G>=b+r) on r>=0, not exponential. No growing-kappa arithmetic uniformity is claimed: that would need a finer shrinking-strip local limit.
