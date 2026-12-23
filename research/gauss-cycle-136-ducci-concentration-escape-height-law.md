# Pass 151/223 — full concentration/escape law for mixed Ducci height profiles

Manifest 000136, title only; independent mathematical work. Previous [Euclidean law](https://github.com/eliottcassidy2000/math/commit/9d62fa43224076965d04fee07998596d6d49b81f) treats all multiplicities, and gives the diffuse Gaussian constant. Here the entire set of limiting constants has a structural parametrization.

Use active degrees d even >=8. Let w_n,d>=0, finite support, sum_d w_n,d²=1 (normalized multiplicities). X_d are independent root-log variables, X_d⇒X=−log|1−e^(iΘ)|; mean a_d in l2, EX=0, variance of X is sigma²=pi²/12. Then every subsequence of the normalized log surcharge E[(sum w_n,d X_d)_+] has a further limit
E[( sum_d u_d X_d + sum_{j>=1} v_j X'_j + sigma sqrt(1−||u||²−||v||²) Z )_+],
where u_d>=0 keeps named finite-degree atoms, v_j>=0 is nonincreasing and captures concentration escaping to degrees infinity, and Z is standard normal; X'_j are independent copies of X, and all three registers are mutually independent. Both u,v belong to l2 and their squared norms sum to <=1. Conversely every such (u,v) is attained by normalized integer multiplicity profiles. This distinguishes genuinely escaping mass from a Gaussian residual rather than identifying both by radius.

## Extraction and proof
Diagonal compactness gives coordinatewise w_n,d→u_d, with ||u||²<=1 by Fatou. Choose D_n→infinity sufficiently slowly that the first D_n coordinates satisfy ||w_n,<=D_n−u||_2→0 (here the comparison extends the truncated vector by zero). This initial sum converges in L² to sum u_d X_d: centered parts have bounded variances, while mean error is at most ||a||_2 times l2 weight error.

For the tail d>D_n, sort the finitely many nonnegative weights decreasingly (zeros appended). Take a further subsequence so each sorted coordinate converges to v_j. Then ||v||²<=1−||u||². The tail's distribution can be replaced by independent copies of X with vanishing L² error. Indeed weak convergence plus uniform moments above order two implies convergence in quadratic transport distance (couple inverse CDFs at the same uniform parameter). Couple each degree separately; after centering the individual errors, variance of weighted error sum is at most sup_{d>D_n} W2(X_d,X)^2, tending to zero. Mean error is at most ||a_{d>D_n}||_2, also tending to zero. The coupling uses disjoint randomness from the finite-degree register.

Now choose J_n→infinity slowly enough that the truncated sorted weight vector approaches v in l2. Its contribution, under the iid coupling, converges in L² to sum v_j X'_j. Remaining weights have maximum tending to zero (for any fixed J the largest remaining is eventually at most v_J+o(1), then send J to infinity). Their squared mass tends to gamma²=1−||u||²−||v||². If gamma=0 this part vanishes in L². Otherwise Lyapunov's CLT gives sigma gamma Z. The three finite-n pieces use disjoint random coordinates and hence the three limiting distributions are independent, as is also seen from characteristic functions. Uniform second moments make positive parts uniformly integrable, so the claimed normalized surcharge convergence follows.

## Realizing all profiles
Truncate u and v to their first m entries; put the latter weights on distinct very large degrees, disjoint from the former. Allocate the remaining squared weight equally to m further distinct large degrees, making its maximum tend to zero. The sum has squared mass 1. Rounding these finite vectors after multiplication by an arbitrarily large integer, then renormalizing, changes l2 distance by o(1) and hence the sum by o(1) in L², using bounded variances and the l2 mean vector. Thus actual integer multiplicities realize every limit.

Corollaries: a diffuse profile has u=v=0 and recovers sqrt(pi/24). A single escaping dominant degree has v=(1,0,...) and coefficient Cl₂(pi/3)/pi. A fixed dominant degree has u supported there and exact finite-degree coefficient E X_d^+. An arbitrary combination adds at the law level before taking positive part, not at the level of individual coefficients. This is the missing distinction between a named panel, a migrating panel, and genuinely dispersed noise.

Archive roots:
- [Dominant angular atom and simplex forest edge](https://github.com/eliottcassidy2000/math/commit/975e3765b9666847fb7cbce6c5ba4c498bff75f5): the analogue here is an atom that escapes degree labels yet retains macroscopic weight.
- [Named-pair Paley-13 switch inside 27-clock](https://github.com/eliottcassidy2000/math/commit/a29e61270815a7a373fbfcefefbc2dfa3055aff8): preserving identity vs only a sorted weight.
- [Escaped split-tube first passage on cubic scale](https://github.com/eliottcassidy2000/math/commit/31845cf7904b956d3f89b688cc762ffa2c65822b): the residual here is Gaussian only after subtracting every surviving atom.
- Peer Hadamard's ternary transitive complex keeps the original loop exactly once amid increasing fresh homology; our pinned u register similarly must be transported rather than averaged away. The objects remain different.

Next: precise effect of the inactive degree-four and degree-six axes, including unbounded relative mass.
