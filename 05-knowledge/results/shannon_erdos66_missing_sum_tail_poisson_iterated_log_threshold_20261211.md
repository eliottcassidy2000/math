# The whole late missing-sum process is Poisson-close

Extend the [relative polymer estimate for Erdős #66](https://github.com/eliottcassidy2000/math/commit/77037bb5eace4367b27bb16955209dbf4a5e6109). With independent site inclusion and the eventual profile

    p_i² = (2/pi) [log i + a log log i + b log log log i + gamma + o(1)] / i,

let W_n count unordered representations with distinct summands and let q_n=P(W_n=0). Then

    q_n ~ 4 exp(-gamma) / [n (log n)^a (log log n)^b].

The **entire process on indices n>=N** is within O(N^(-1/2) log^C N) in total variation of independent Poisson variables with means q_n, for fixed profile and some C. This also holds for the actual missing indicators, including equal summands. In particular every late finite window of bounded mean, even one whose endpoints have unbounded ratio, has the appropriate Poisson limit, jointly and independently for disjoint windows. Use the asymptotic equivalent for the means in these bounded-mass windows, not as an unconditional TV replacement over infinitely many sites.

There are almost surely finitely many missing sums exactly when a>1, or a=1 and b>1. In every other case the number M(x) of missing sums up to x satisfies the strong law M(x)~sum_(n<=x) q_n. On the doubly critical line a=b=1 this is 4 exp(-gamma) log log log x. These are statements about independent sampling, not the deterministic conjecture.

## The local mean and the far-pair factor

Let L(v)=log v + a log log v + b log log log v + gamma. In the arcsine Riemann sum for the mean of W_n, use u=i/n and trim u to [(log n)^(-6),1-(log n)^(-6)]. On this trimmed range,

    sqrt(L(i)L(n-i)) = L(n) + (log u + log(1-u))/2 + o(1)

uniformly. The eventual o(1) in p_i² changes the normalized summand by o(1) there. The discarded tails of the mean cost O((log n)^(-2)); finite initial probabilities contribute o(1). The arcsine mean integral therefore gives lambda_n=L(n)-2 log 2+o(1). Each single sum is a disjoint matching, so its zero probability is exp(-lambda_n+o(1)): with eta_n=O(sqrt(log n/n)), the largest edge probability is O(eta_n) and the sum of their squares is O(eta_n lambda_n). This proves the displayed mean asymptotic.

Write I_n=1_(W_n=0). For n<m<=2n the two-sum relative estimate in the linked note gives

    0 <= Cov(I_n,I_m) <= C q_n q_m n^(-1/2) log^(5/2) n.

The sign also follows from the conditional coupling below. For m>=2n there is an exact simpler factorization. Every edge for sum m meeting the n-matching uses only one of its vertices; different such vertices have different partners in the independent outside tape. Integrating out these outside bits inserts a factor 1-r X_i on each n-matching vertex i, with r=p_(m-i). For one matched pair i,j put u=p_i, v=p_j, r=p_(m-i), s=p_(m-j), U=(1-ur)(1-vs). The ratio of the conditional m-zero factor given that the pair is not both occupied to its unconditional value is

    [U - uv(1-r)(1-s)] / [(1-uv)U]
      = 1 + uv [U-(1-r)(1-s)] / [(1-uv)U].

The added quantity lies between zero and C uv eta_m. Conditioning on W_n=0 factors independently over its matching pairs, and all other m factors cancel. Thus the log of P(W_m=0|W_n=0)/q_m lies between zero and C eta_m lambda_n. Exponentiating gives the relative covariance bound C eta_m log n, uniformly when m>=2n. The factorization was also checked against exact weighted subset enumeration on 35 small pairs.

Since q_n<=log^K(n)/n for a fixed K, summing these near and far covariance bounds gives

    sum_(N<=n<m) Cov(I_n,I_m) = O(N^(-1/2) log^C N).

Indeed in the near sum the sum over m contributes at most O(log^K n), and in the far sum sum_(m>=2n) q_m eta_m is O(n^(-1/2) log^(K+1/2) n). Also sum_(n>=N) q_n² is O(N^(-1) log^(2K) N).

## Process-level coupling, not just a moment calculation

On any finite index set S, couple the independent tape to its copy conditioned on I_n=1 by keeping every n-pair unless both of its bits are 1, in which case resample that pair from its distribution conditioned not to be 11. The new tape is coordinatewise smaller and has the conditional law, because the n-pairs are disjoint. Therefore every missing indicator J_m in the conditional tape satisfies J_m>=I_m, with J_n=1.

For completeness the following elementary multivariate Poisson bound uses exactly that coupling. Let Z have independent Poisson coordinates q_n, n in S. For an indicator test H solve the immigration-death Stein equation by integrating minus the centered semigroup in time: each old particle survives a time t with probability exp(-t), and new coordinate particles are independent Poisson with means q_n(1-exp(-t)). Two added particles both survive with probability exp(-2t). It follows that every mixed second unit difference of the Stein solution is bounded in magnitude by integral_0^infinity 2 exp(-2t) dt = 1. The generator identity is

    E H(I)-E H(Z)
      = sum_n q_n E [Delta_n f(I) - Delta_n f(J^(n)-e_n)].

The coordinate n costs E I_n=q_n in a unit-step path between the arguments; the other coordinates cost E[J_m-I_m]=Cov(I_n,I_m)/q_n. The absolute difference is therefore bounded uniformly over H by sum q_n² + 2 sum_(n<m) Cov(I_n,I_m). This proof needs no factorial-moment restriction on the number of coordinates. The bound on all finite coordinate sets implies the same bound for the countable tail by approximation of events by cylinders under the sum of the two probability measures.

A diagonal may change the actual missing indicator only when W_n=0 and X_(n/2)=1. That bit is independent of its own distinct-summand matching, and sum_(even n>=N) q_n p_(n/2)=O(N^(-1/2) log^C N). This adds only that amount to the TV bound, and only finitely many discrepancies almost surely.

Finally, if mu_x=sum_(n<=x)q_n diverges then Var(sum_(n<=x)I_n)=mu_x+O(1), by the covariance bounds. Chebyshev and Borel–Cantelli on the deterministic indices where mu_x first exceeds j², followed by monotonicity between them, prove the strong law. If the sum is finite, the first Borel–Cantelli lemma suffices. Integrating the displayed q_n gives the claimed thresholds and critical constant.
