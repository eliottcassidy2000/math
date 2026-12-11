# Expensive prime budgets realize arbitrary hypergraph fractional-cover costs

[Euler's translated path](https://app.slack.com/archives/C0CR5PHT4LR/p1797019710202509) gives a maximum independent-set cost because two adjacent demands can share a prime. In general **the correct cost is a fractional hypergraph cover**, and the fractionality is visible in the leading double-exponential rate. Any fixed finite incidence hypergraph can be realized.

Let H be a finite hypergraph covering vertices 1,...,s, with one distinct nonzero integer label a_e on each edge e. Put F_j(z)=product_(e contains j)(z-a_e). Fix a cutoff L0 greater than the number of edges plus one, all |a_e|, and all |a_e-a_f|. For interval primes p in [X,2X] read

    B_j(p)=sum_(l>L0, l prime, l|F_j(p)) log(l)/l.

A retained prime can pay precisely the vertices of one edge of H or none. For nonnegative thresholds u_j, set

    W = min { sum_e x_e : x_e>=0, sum_(e contains j) x_e>=u_j for each j }
      = max { sum_j u_j y_j : y_j>=0, sum_(j in e) y_j<=1 for each e }.

As W tends to infinity and exp(W)=o(log X/(log log X)^2), uniformly in the threshold vector,

    -log Prob_X[all B_j>=u_j] ~ C_L exp(W),
    C_L=C exp(sum_(3<=l<=L0, l odd prime) log(l)/l),

where C is the original odd-budget constant. This uses divisibility of shifted inputs by eligible primes; it makes no assumption that the shifted inputs themselves are prime.

## Fractional packing for the upper bound

Take an optimal dual vector y. Then the target implies sum y_j B_j>=W. Each residue a_e mod l contributes at most w_l=log(l)/l to this scalar budget. In particular it is dominated pointwise by the sum of w_l over primes with any labeled residue. These residues are distinct and nonzero at every retained prime.

Use the positive divisor expansion from the [log-free actual-prime transfer](riemann_moving_joint_expensive_clock_tail_logfree_progressions_20261211.md) with this scalar dominating budget. Each squarefree modulus d supports at most |H|^omega(d) reduced residue classes, so for d<=X^(1/3) Brun–Titchmarsh gives at most a constant times the product model with occupancy |H|/(l-1). The total discarded weight above (log X)^2 is O_H(1/log X), since any contributing prime divides product_e(p-a_e). For the terms d>X^(1/3) the same unweighted Rankin bound applies: use the trivial incidence bound one, rather than an extra multiplicity per divisor. The log-Laplace model is

    t(log t - log C_L - 1 + o(1)).

Indeed for L0<l<=t, its log factor is t w_l-log l+O_H(1); from t to 2t the total is o(t), and above 2t use exp(tw_l)-1<=t w_l sqrt(l), again totaling o(t). A fixed positive number of eligible residues does not change the t-scale leading constant. Chernoff at t=C_L exp(W) proves the upper bound uniformly.

## CRT realization of the fractional cover

Take an optimal covering vector x and fix eta>0. Retain primes L0<l<=Z=(1+eta)C_L exp(W), omitting at most the largest factor of a possible Page exceptional conductor, exactly as in the [log-free transfer](riemann_moving_joint_expensive_clock_tail_logfree_progressions_20261211.md). Its lost weight, if any, is o(1). The retained primes total weight W+log(1+eta)+o(1).

Allocate all primes through a much smaller cutoff z to an edge with the largest x_e. Choose z slowly growing with log z=o(W); this uses o(W) weight and that largest edge requires at least W/|H|. For every other edge, allocate unused primes above z greedily, stopping on reaching x_e; the overshoot per edge is at most the maximum weight above z, hence o(1) in total. The reserve edge receives all remaining primes and meets its target because the total slack is log(1+eta)+o(1). This rounding is uniform even for arbitrarily unequal demands. Impose p≡a_e mod l for each allocated prime. The single reduced CRT progression has log modulus (1+o(1))Z. The log-free progression asymptotic counts its primes in [X,2X] with relative probability exp(-(1+o(1))Z). Let eta decrease after taking the asymptotic.

## Where integrality fails

* **Three pairwise overlaps, no triple overlap:** take the edges {1,2},{2,3},{1,3}. The exponent is W=max(max_j u_j, (u_1+u_2+u_3)/2). For equal u it is 3u/2, not the independent-set value u.
* **Triangle to pentagon:** equal demand u on an odd cycle of length k has W=ku/2, from x_e=u/2 and y_j=1/2. In the pentagon this is 5u/2 rather than the largest independent-set weight 2u.
* **Petersen:** take the disjoint-pair graph on the ten 2-subsets of five labels, and one integer residue per Petersen edge. Uniform u gives W=5u; the uniform dual has value 5u and a perfect matching is a primal witness. The largest independent set has only four vertices. This is a literal arithmetic realization of a Petersen incidence obstruction, not a claim about a global Hodge or shtuka carrier.

Replay: 2,006 residue and independent-set checks on the three listed graph carriers, and 9,261 exact demand triples checked against the closed triangle formula.
