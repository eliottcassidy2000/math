# The merged prime tail has a bivariate prefactor and independent microscopic overshoots

Keep the [three-state mixed setup](riemann_mixed_prime_tail_merged_three_state_interface_20261211.md): F counts actual base-2 failure weights at p-1, and R counts eligible weights at p+1, for interval primes p=5 mod 8. With z_F<=z and (1-z_F/z) log z -> lambda<infinity, use t=(z+z_F,z). Let K be the independent-model log moment and m=grad K(t) its exact tilted mean. For z=o(log log X), the hard tail on actual primes satisfies

    Prob_X[(F,R)>=m] ~ exp(K(t)-t·m)
                      / [2pi t_F t_R sqrt(det Hess K(t))].

Given this event, the vector (t_F(F-m_F),t_R(R-m_R)) tends to **two independent mean-one exponentials**. The model categorical covariance still has a strictly negative off-diagonal entry at the normal scale. Independence here is a microscopic overshoot law, not a statement that the two budgets or their marks are independent.

## Damping both microscopic frequencies

Set Y_i=t_i(V_i-m_i) for V=(F,R), and work under the model tilt. At a prime l in a compact part of the merged interface, all three tilted state probabilities are bounded below. Apart from an irrelevant centering phase, the two-frequency characteristic factor is

    P_0 + P_F exp(i xi_F t_F w_l) + P_R exp(i xi_R t_R w_l).

The exact identity for its modulus squared gives a uniform bound exp(-c(||xi_F t_F w_l||² + ||xi_R t_R w_l||²)), where the norm is distance to 2pi Z. Indeed retain just the F-versus-empty and R-versus-empty terms in 1-|factor|²; the F-versus-R term is nonnegative. Thus neither coordinate can hide its alias in the other coordinate.

If both frequencies have magnitude at most c_0/log z, a fixed compact interface band gives gaussian damping exp(-c z |xi|²), since the scores t_i w_l are comparable to log z and the band has order z/log²z primes. For |xi|_infty<=M fixed, choose two disjoint narrow subintervals of that band. They can be chosen so that for either coordinate, all cross-subinterval score differences stay in a fixed interval [d,D] with d>0 and MD<pi. This uses t_F w_l=2log z-lambda-2s+o(1), t_R w_l=log z-s+o(1) at the interface coordinate s. Pair a positive proportion of primes between them. For any pair and either frequency, the sum of the two squared distances is at least a constant times xi_i², because the phase difference of the pair has no wrap. Consequently the entire annulus c_0/log z<=|xi|_infty<=M has damping exp(-c_M z/log^4 z). This is the two-coordinate form of the [one-mark alias argument](https://github.com/eliottcassidy2000/math/commit/f7562fb6a688166f72dd628b6c5bd038c18ec2e3).

## Complex transfer and a local limit

The mixed typed-divisor expansion transfers the centered characteristic function to the arithmetic tilt with error O_M(z^-A) for every fixed A, uniformly on the compact frequency box. To see the quantitative point, use the complex coefficients exp((1+i xi_i)t_i w_l)-1 of the two mutually exclusive types. For |xi_i|<=M their absolute values are bounded by a fixed multiple of exp(t_i w_l)-1 (integrate the exponential along the straight segment). Thus the intermediate and high-divisor absolute Rankin bounds in the [mixed tail proof](riemann_kummer_failure_and_opposite_eligible_joint_tail_20261211.md) still apply and, relative to exp K(t), are O_M(exp(-c log log X+O_M(z))). In the small range the relative Chebotarev error is super-log-power by the same fixed-exponent Siegel bound and the polynomial-log discriminant bound. The absolute small-range coefficient mass is at most exp(K(t)+O_M(z)): enlarging each local positive coefficient by a fixed factor changes the log product by O_M(z), using primes up to a fixed multiple of z and the convergent far tail. The truncation error is O_M(z/log X) relative to the real moment. These estimates are all o(z^-A) in the stated range; the same comparison at zero normalizes the arithmetic tilt.

Write Sigma for the limiting covariance of sqrt(z)(V-m) under the model tilt, which is positive definite by the [categorical covariance calculation](riemann_mixed_prime_tail_merged_three_state_interface_20261211.md), and let D=diag(2,1). In a gaussian-sized frequency neighborhood the centered characteristic functions of Y/sqrt(z) converge to the normal characteristic function with covariance D Sigma D. The damping estimates and bounded-frequency transfer yield for Schwartz tests f with compact Fourier support

    z E_t[f(Y)] -> [1/(4pi sqrt(det Sigma))] integral_R² f(y)dy.

Here Fourier inversion is followed by the substitution xi=h/sqrt(z); the compact annulus is negligible and the near-origin bound permits dominated convergence. This local limit concerns both model and actual primes.

There is a uniform O(1/z) bound for every translated unit square: majorize its indicator by a constant times the translated product of squared sinc functions of sufficiently small frequency. Its Fourier transform is integrable and compactly supported, and the absolute characteristic integral is O(1/z) independently of translation. Approximate any compact smooth test by functions of compact Fourier support using a smooth frequency cutoff; the approximation converges in Schwartz norms, so the local unit-square bound controls the error summed over all squares. Thus the scaled measures have the normal-density constant as a vague local limit. The same square bound makes the weighted positive-quadrant tail integrable uniformly: after multiplication by z, the sum outside a large coordinate box is bounded by a convergent exponential series. Boundaries of finite rectangles have limiting Lebesgue mass zero.

Undoing the tilt now integrates exp(-y_F-y_R) over the positive quadrant. The integral is one, so the prefactor is asymptotic to 1/(4pi z sqrt(det Sigma)), equivalently the exact-Hessian expression above. Replacing the lower quadrant bounds 0,0 by fixed x,y>=0 multiplies the integral by exp(-x-y). This proves the exponential overshoots jointly without assuming product independence of any finite mark bank.

At the completely merged front lambda=0, the covariance formula yields det Sigma=J=4pi/(9sqrt(3))-1/3, so the prefactor constant is explicit. Replay: 120,000 two-frequency interface test points checked the exact categorical characteristic identity and its two separate empty-state contributions. This numerical check does not replace the alias-pair proof.
