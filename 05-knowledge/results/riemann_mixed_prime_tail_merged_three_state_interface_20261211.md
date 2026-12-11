# Two competing prime fronts have a three-state interface

The [mixed failure/eligibility tail](riemann_kummer_failure_and_opposite_eligible_joint_tail_20261211.md) has an actual base-2 failure mark F at p-1 and an eligible mark R at p+1. An odd prime cannot carry both. When their two fronts approach within z/log z, the interface is not a pair of independent logistics. It has three states and an explicit dilogarithmic correction.

Let z_F<=z both grow, with (1-z_F/z) log z -> lambda in [0,infinity). Tilt the budget vector (F,R) by t=(z+z_F,z), using w_l=log(l)/l. In the independent model the mutually exclusive states F,R,0 have original probabilities 1/(l(l-1)), 1/(l-1), and the complement. At prime l=z(1+s/log z), uniformly for bounded s, the tilted probabilities converge to

    (p_F(s),p_R(s),p_0(s)) =
      (exp(-2s-lambda),exp(-s),1) / [1+exp(-s)+exp(-2s-lambda)].

The same empirical profile holds under hard conditioning at the model saddle means on actual primes, as detailed below. This extends the one-mark [hard-tail interface](https://github.com/eliottcassidy2000/math/commit/e9404f3a139a1f97d508a02c8869102dad422801) to competing marks rather than treating the two types as independent.

## Exact second-order partition-function correction

Write K(t) for the model log moment, S(y)=sum_(3<=l<=y) w_l, and Theta(y)=sum_(3<=l<=y) log l. Define the exact finite baseline

    H(t) = z S(z) + z_F S(z_F) - Theta(z) - Theta(z_F).

Then

    K(t)= H(t) + [I(lambda)+o(1)] z/(log z)^2,

where

    I(lambda)=integral_R { log(1+e^(-s)+e^(-2s-lambda))
                          - max(0,-s,-2s-lambda) } ds
      = pi²/3 - lambda²/4
          + { -acos(exp(lambda/2)/2)²,   lambda<=2 log 2;
              acosh(exp(lambda/2)/2)²,   lambda>=2 log 2 }.

The merged value I(0)=2 pi²/9 is different from the sum pi²/3 of two separated slope-one interfaces; the latter is recovered as lambda tends to infinity.

To prove the expansion, drop O(1/l) from the two local log probabilities for l below a fixed multiple of z, costing O(log log z). The max of the resulting scores chooses F through z_F and R through z, giving exactly H(t). In a compact s-window the differences converge to the displayed integrand. The prime number theorem in intervals of length comparable to z/log z gives counting measure ds times z/(log z)^2. The margin between the winning state and the others is at least c|s|-O(1) for z/2<=l<=2z, so the discarded window has exponentially small relative integral; unit s-intervals have O(z/(log z)^2) primes uniformly, by Brun–Titchmarsh. Below z/2 or on [2z,Kz] the margin is at least a fixed multiple of log l; below z^0.9 it grows faster, making those contributions o(z/(log z)^2). Above a sufficiently large Kz, use exp(v)-1<=v exp(v) with exp(t_F w_l)<=l^(1/4); that tail is also o(z/(log z)^2).

For the integral put y=s+lambda/2 and A=exp(lambda/2). The difference is even in y, and for y>=0 the baseline is max(0,lambda/2-y). This yields twice the integral of log(1+A exp(-y)+exp(-2y)) on y>=0, minus lambda²/4. Factor the quadratic into (1+r exp(-y))(1+r^(-1)exp(-y)). The result follows from the [dilogarithm identities](https://dlmf.nist.gov/25.12): for A<=2 one uses the real circle formula with r=exp(i acos(A/2)); above 2 one uses the real inversion identity with r=exp(acosh(A/2)).

## Two-dimensional hard conditioning on actual primes

Let m=(m_F,m_R)=grad K(t) be the **exact model tilted mean**, and take p uniform in [X,2X] with p=5 mod 8, with z=o(log log X). For thresholds m_F,m_R,

    log Prob_X[F>=m_F,R>=m_R]
      = H(t)-t·m + [I(lambda)+o(1)] z/(log z)^2.

Conditional on that event, in any fixed s-interval the proportion of primes with each mark converges in probability to its corresponding probability above averaged over the interval. The statement uses exact saddle means, not arbitrary thresholds having only their leading addresses specified.

Here are the moment and normal-window details. The three-range positive expansion in the [mixed two-tilt proof](riemann_kummer_failure_and_opposite_eligible_joint_tail_20261211.md) gives relative 1+o(1) equivalence between arithmetic and model moments, also if either tilt is perturbed by O(sqrt(z)) and any fixed interface-band count is given a fixed real exponential factor. Indeed the modified coefficient in that band's type is exp(t_i w_l+a)-1, still nonnegative for every fixed a, and bounded by a fixed multiple of the unmodified coefficient. The intermediate Rankin estimate changes by at most exp(O(z)) relative to the model, still beaten by the log-power cutoff; the very large divisors remain negligible. These same bounds control the model terms outside the small Kummer modulus, so the moment comparison is two-sided. The deterministic truncation of weights costs o(1) after either tilt.

The tilted covariance matrix times z tends, uniformly under those O(sqrt(z)) tilt perturbations, to the integral of the two-coordinate categorical covariance with probabilities p_F,p_R,p_0. Indeed w_l²~(log z/z)² on the compact interface, and the above exponential localization makes the contribution outside large fixed s-windows arbitrarily small after rescaling. On l<z^0.9 deviations from the favored state are superpolynomially small; for z^0.9<=l<z/2 the margin is at least (1/2)log l eventually, so summing the squared weights gives o(1/z). On l>2z the analogous bound follows from the empty-state margin and, far out, the factor l^(1/4) on the tilted probability. This matrix is positive definite because all three probabilities are positive. Taylor expansion of K at perturbations h sqrt(z) gives a bivariate normal tilted window for sqrt(z)((F,R)-m); relative moment equivalence transfers that limit to arithmetic primes. At lambda=0 the covariance is explicit: put J=4pi/(9sqrt(3))-1/3; the entries are ((1+J)/2,-J; -J,2J). This follows by integrating p_F p_R and the derivatives of p_F,p_R.

Under the arithmetic tilt, the positive quadrant inside a fixed bounded normal window has probability bounded below. Undoing the tilt on that rectangle costs exp(-O(sqrt(z))). Chernoff gives the matching upper bound at m, so the error is o(z/(log z)^2). Likewise, each tilted empirical band count concentrates with probability exp(-Omega(z/(log z)^2)) for a fixed fractional discrepancy: apply the independent Bernoulli bound and transfer its count moments as above. Conditioning on the hard event costs only exp(O(sqrt(z))) relative to this bound, so the interface survives. This proves both the normal-window claim and the stated correction for actual primes.

Replay: 2,880,000 midpoint terms in twelve interface integrals, verifying the closed form and categorical covariance identities to absolute discrepancy below 4e-8.
