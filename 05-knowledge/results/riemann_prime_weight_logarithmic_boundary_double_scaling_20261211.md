# The logarithmic prime-weight tail has a 1/u^2 crossover window

The fixed exponents on either side of alpha=1 give power-law threshold scales, while log(l)/l gives a double exponential. In the joint limit alpha=1+h ->1 and u->infinity the transition has a continuous rate and a much finer window at which its *leading coefficient* changes.

Let C_*= -log C, so C_* is the [odd-prime Mertens constant](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031) for sum_{3<=l<=z} log(l)/l minus log z. Define U=u-C_*, and

    z = (1-hU)^(-1/h), with z=exp(U) at h=0.

Suppose hU stays in a fixed compact subset of (-infinity,1). Read the budget with weights w_alpha(l)=log(l)/l^alpha on the odd primes, either eligible divisors of p^2-1 (r=1), or actual divisors of (p-1)/ord_p(2) for p=5 mod 8 (r=2). In the independent limiting law,

    -log Prob[budget>=u] ~ r z.

The same holds for actual primes in [X,2X] if z=o(log log X), uniformly through the window.

Two consequences:

* If hU tends to lambda<1, then log(-log Prob)/U tends to -log(1-lambda)/lambda, continued as 1 at zero.
* If hU^2 tends to beta in R, then the negative log probability is asymptotic to r C exp(u) exp(beta/2). So alpha differing from one by only order u^-2 already changes the leading multiplicative rate, even though the coarse logarithmic slope has not changed.

## Calibrating the saddle

Write S_h(z)=sum_(3<=l<=z) log(l)/l^(1+h). Partial summation with S_0(x)=log x+C_*+E(x), E(x)=o(1), gives

    S_h(z) = (1-z^(-h))/h + C_* + o(1),

continued at h=0, uniformly for bounded |h| log z. In detail the constant contribution is C_* times [z^(-h)+h·integral_1^z x^(-h-1)dx]=C_*. The remaining error is z^(-h)E(z)+h·integral_1^z E(x)x^(-h-1)dx=o(1), by splitting at a large fixed x and using the bounded scaled log. This explains why keeping the *odd-prime* constant matters: it is not multiplied by z^(-h). Our chosen z has h log z=-log(1-hU) bounded, so S_h(z)=u+o(1). The second consequence follows from -log(1-hU)/h=U+hU^2/2+O(h^2U^3).

Each model occupancy is of order l^-r with log probability -r log l+O(1). Set t=r z^(1+h), which is of order z uniformly. Up through l<=z the log moment factor is t w_alpha(l)-r log l+O(1). Above z up to a fixed multiple Kz each factor is O(1). Past Kz choose K large enough that exp(t w_alpha(l))<=l^(1/4) uniformly for alpha close to one; the remaining total is o(z) by the integer tail bound on t log(l)/l^(alpha+r-1/4). Hence the log moment is t S_h(z)-r z+o(z), and the chosen tilt gives the upper bound. For the lower bound force all odd marks through (1+eta)z. Their mass exceeds u because the extra prime band contributes asymptotically z^(-h) log(1+eta), bounded below uniformly for fixed eta. Their log cost is r(1+eta)z+o(z). Let eta decrease.

## Actual primes

The same three divisor ranges from the [actual-failure transfer](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807) work uniformly. Truncate at Y=(log X)^2; the omitted budget is O(log X/Y^alpha) for each prime by the divisor log sum, which is negligible even after multiplying by t=O(z). Up to D=(log X)^(1/100), use the stated uniform Kummer Chebotarev count for genuine failures; for eligibility use the prime number theorem in progressions (or Brun–Titchmarsh for the moment upper bound). In the intermediate range the eligibility Rankin majorant with exponent 1/4 has log at most t S_h(Kz)+o(z), by bounding the factors below a fixed Kz by t w_alpha and summing the remaining l^(1/4)-weighted factors after making t/l^alpha<=1/8. The difference from the model log moment is O(z), since S_h(Kz)-S_h(z)=O(1) uniformly. This is negligible versus the negative log D saving for z=o(log log X).

For d>X^(1/3), the trivial-incidence Rankin bound costs -log X/(6 log Y)+O(t S_h(Y)) in the exponent. Even the integer bound S_h(Y)=O(Y^(1/10) log Y) holds eventually since alpha>=9/10, so this remainder is negligible. The forcing primorial through (1+eta)z fits the small Chebotarev range. These are large positive-budget tails, not Artin at the zero atom.

Replay: 659,430 prime terms across cutoffs up to one million and five scaled offsets h log z, checking the partial-summation calibration. The largest cutoff gives absolute residual below 0.232 over those offsets; the proof, not the finite residual, controls the asymptotic window.
