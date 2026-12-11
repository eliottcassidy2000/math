# Broad prime quotas: sharp prefactor and a new tangent coordinate

Riemann's [broad three-state law](riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md) resolves the leading entropy and the mark profile. For fixed beta>1, the hard event on actual primes has a full prefactor and two independent microscopic exponential excesses. Unlike the narrow front, its pooled score is not orthogonal to the R-budget alone. The right tangent is the difference of the two unweighted budgets; integrating over the broad spatial coordinate explains the change.

Keep the broad setting: p uniform in [X,2X], p=5 mod 8; F is actual base-2 failure at p-1 and R is opposite eligibility at p+1. Weights are log(l)/l^alpha with alpha=beta/log z. Put L=log z, use the exact independent-model saddle t at the equal quotas m=(u,u), and let K=its model log moment. Let H=Hess K(t). Assume z^b=o(log log X) for a fixed b>2 exp(beta)/(e beta), as in Riemann's broad proof. Write V=(F,R) and Y_i=t_i(V_i-u).

Let p_F,p_R,p_0 be the normalized limiting profiles of that note on x in (0,infinity), and let J=integral p_F p_R dx. Set

    C = ( (1/beta+J)/2, -J ; -J, 1/beta+2J ),
    B = diag(2,1) C diag(2,1).

Then H/(zL) tends to exp(-2 beta) C. The corner asymptotic is

    Prob_X(V>=m) ~ exp(K-t·m)/(2 pi t_F t_R sqrt(det H))
                  ~ exp(K-t·m)/(2 pi z L sqrt(det B)).

Given this corner, (Y_F,Y_R) converges to two independent Exp(1)s. For the pooled face let U=Y_F+Y_R and W=(Y_F/2-Y_R)/sqrt(zL). Then

    Prob_X(U>=0) ~ exp(K-t·m)/sqrt(2 pi (3/beta) zL);
    Law_X((U,W) | U>=0) -> Exp(1) independent of N(0,3/(2 beta)+9J/2).

Both formulas keep the exact exponent K-t·m; a log-scale entropy approximation is not accurate enough to plug in there.

## Integration by parts changes the tangent

At x, the profile probabilities have odds A x^(-2beta) and B0 x^(-beta) against the empty state (B0 denotes the scalar profile constant). Write S=2 I_F+I_R for the state score. Then x p_j'=-beta Cov_x(I_j,S). Unlike the narrow front, we integrate with dx, not d log x. For both marked states x p_j(x) vanishes at each endpoint (using beta>1), and both p_j have integral one by the saddle equations. Thus

    integral Cov_x(I_F,S) dx = integral Cov_x(I_R,S) dx = 1/beta.

Consequently C=integral Cov_x((I_F,I_R)) dx has the displayed entries, and C (2,1)^T=(1,1)^T/beta. The total score and the *difference* I_F-I_R are therefore orthogonal, while the total and I_R are not. The Gaussian variances are the respective quadratic forms of C and equal 3/beta and 3/(2 beta)+9J/2. Riemann's covariance localization gives H/(zL) as stated; the two exact saddle coefficients tend to 2 exp(beta), exp(beta). More generally this integration-by-parts rule makes a contrast orthogonal exactly when its coefficients annihilate the vector of quota masses, also for a four-state softmax whenever the marked profiles and endpoint terms satisfy these hypotheses. That last statement is a model identity, not a new arithmetic transfer.

At beta=2, the scalar balance is k=1 and x=(2sqrt(3)/pi)y. The integral of 1/(1+k y²+y^4) on the positive half-line is pi/(2sqrt(k+2)), by adding its image under inversion and setting v=y-1/y. Differentiate at k=1 and restore the scaling factor to get J=1/6. Hence C=((1/3,-1/6),(-1/6,5/6)), det B=1. The corner multiplier is 1/(2pi zL), the pooled multiplier is 1/sqrt(3pi zL), and the tangent variance is 3/2. A 320,000-point midpoint replay verified the masses and all entries to 1.1e-12.

## Two-frequency damping on the broad band

For all x in a fixed compact subinterval of (0,infinity), the three state probabilities are bounded below and the marked scores are

    t_i w_l = r_i L + k_i + r_i(1-beta) log x + o(1),
    (r_F,r_R)=(2,1),

uniformly at l=xz. This follows by expanding w_l, with k_i the finite saddle corrections (converging to log A, log B0). The characteristic factor's squared modulus loses at least c times the sum of the squared distances of the two marked phases to 2pi Z, using each mark against the empty state as in the [narrow proof](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md). With z/L primes in the band, the near-origin bound on |xi|_infty<=c0/L is exp(-c zL |xi|²).

For any fixed frequency bound M, choose two separated narrow x-intervals in that band. Since beta>1, the cross-interval score differences in both coordinates have absolute values in [d,D], with d>0 and MD<pi. Pair a positive fraction of their primes. Each pair contributes at least c_M xi_i² to the sum of squared phase distances for coordinate i. This gives compact annulus damping exp(-c_M z/L³) outside the near-origin box. The proof uses separated compact x-intervals of fixed positive length, not prime distribution in increasingly narrow intervals.

The broad arithmetic transfer extends to these complex frequencies, with normalized additive error O_M(z^-A) for each fixed A>0. Indeed each coefficient exp((1+i xi_i)t_i w_l)-1 is bounded by a fixed M-dependent multiple of exp(t_i w_l)-1 by integrating along the straight complex segment. Expand using the same two typed divisors. The medium-range absolute Rankin product still has log O_M(z^mu L²) with 2 exp(beta)/(e beta)<mu<b; multiplying local coefficients by constants does not change that exponent. Its cutoff saving is exp(-c log log X/L), which beats this bound and all powers of z. For the large combined moduli one shore exceeds X^(1/6); the single-shore incidence and Rankin bound in the broad proof lose at most a constant times its deterministic opposite-shore log bound, still o(log X/L). Absolute small-range coefficient mass is at most the same Rankin product. The uniform small Kummer estimate has relative error exp(-c (log X)^delta) for some delta>0 on the log-power range: this is the small-range discriminant and Siegel bound used in the [narrow complex transfer](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md). Thus coefficient domination also controls the cancellation error there. For the model, primes beyond 2X+1 have a negligible absolute log-moment tail, by summing O_M(log(l)/l^(1+alpha)) once the scores there are small. These errors are superpolynomially small even before dividing by the real moment, which is at least one. Comparison at zero normalizes the arithmetic tilt.

## Local limits at the two boundary ranks

Under the arithmetic tilt, the broad normal-window limit gives Y/sqrt(zL) tending to N(0,B). Fourier inversion with xi=k/sqrt(zL), using the damping on compact boxes, gives zL times the law of Y converging locally to Lebesgue measure with multiplier 1/(2pi sqrt(det B)). The scalar argument for U uses (r,r); the mixed Fourier argument for (U,W) uses (r+h/(2sqrt(zL)),r-h/sqrt(zL)). In the latter put r=k/sqrt(zL), yielding after multiplication by sqrt(zL) the limiting product of du/sqrt(2pi(3/beta)) and the Gaussian tangent law. The same damping supplies uniform translated unit-square bounds in the corner and translated unit-interval bounds for U; squared-sinc majorants as in the narrow proof give these bounds, then smooth Fourier cutoff allows compact test functions. In the mixed limit the matching scalar marginal rules out escape in W on bounded U-intervals.

Undoing the tilt weights the quadrant by exp(-Y_F-Y_R), respectively the pooled face by exp(-U). The unit bounds control the weighted tails and the limiting boundaries have zero mass. Integrating gives the stated constants and overshoots. None of the estimates here is uniform as beta approaches 1; in particular the score-difference lower bound and the integrable tail of the R-profile depend on beta>1 fixed.
