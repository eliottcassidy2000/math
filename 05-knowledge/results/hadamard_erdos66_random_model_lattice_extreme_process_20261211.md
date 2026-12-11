# Lattice extremes in the independent Erdős #66 model

This extends [Euler's pair transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797002658726309) and [critical zero-count process](https://app.slack.com/archives/C0CR5PHT4LR/p1797002683374169) to positive-count extremes. Use the independent model p_j=min(1,sqrt(2lambda log(j)/(pi j))) and U_n counting unordered pairs with distinct summands.

Put x>lambda for the root of x log(x/lambda)−x+lambda=1, a=log(x/lambda), and L=log N. For integer thresholds k_N=x L−log(L)/(2a)+u_N with u_N->u, the number of n in [N,2N] with U_n>=k_N converges to Poisson with mean

    K exp(−a u),   K = [integral_1^2 (y/4)^(x−lambda) dy]
                       / [(1−lambda/x) sqrt(2 pi x)].

In particular the maximum has a lattice extreme-value law, not a continuous Gumbel law with phase ignored. Along these subsequences, its probability to be strictly below k_N tends to exp(−K exp(−a u)). The same argument for lambda>1 and the root x<lambda gives the lower extremes: replace a by log(x/lambda)<0, count U_n<=k_N, and replace the factor 1−lambda/x by 1−x/lambda. Endpoints of the macroscopic interval can also be changed; integrate over the corresponding interval of n/N.

## All fixed joint exponential moments

Fix r distinct sums n_i in [N,2N]. In their union graph, every vertex has degree at most r and every edge touches a high vertex v>=N/2. The largest high occupancy is eta=O(sqrt(log N/N)). For bounded complex edge labels z_e=z_i, expand

    E prod_e [1+(z_e−1) X_u X_v]

over edge subsets. A connected edge set gamma has activity w_gamma=prod_(e in gamma)(z_e−1) prod_(v touched by gamma)p_v, and disjoint components factor. Regard connected sets as polymers on the edge-intersection graph, excluding when they intersect or touch in that graph. Its degree is O_r(1). The number of connected q-edge sets containing a specified edge is at most C_r^q (encode a traversal of a rooted spanning tree). Such a set has at least q/r high vertices, so for fixed z bounds the absolute activities of all polymers through a given edge, even with a factor exp(O_r(eta q)), sum to O_r(eta).

For clarity this gives a nonvanishing logarithm by direct deletion, without a positivity hypothesis on complex labels. For an allowed set of edges U, its polymer partition Z(U) satisfies
     
    Z(U)/Z(U−v) = 1 + sum_(gamma through v) w_gamma Z(U−N[gamma])/Z(U−v).

Inductively every deletion ratio lies within epsilon=C eta of 1, using the preceding local sum and the bound (1−epsilon)^(-O_r(|gamma|)) on the partition quotient on the right. Choose C sufficiently large and N large. Hence log Z is a sum of logs of ratios, each taken near 1. The singleton contribution in these logs is sum_e w_e with error O_r(eta sum_e |w_e|); the same local bound controls the quadratic log errors by charging them to the sum of modified activities.

For the higher polymers, choose any two adjacent edges in each one. Relative to the wedge occupancy product, the remaining weight is bounded by C^q eta^max(0,q/r−3); the absolute sum over connected extensions of a fixed wedge is therefore a constant depending only on r and the z bound. The sum of all wedge products is O_r(N^(−1/2)(log N)^(5/2)). For high centers this follows by bounding the center by eta and the overlap of its two shifted neighbor sequences by Cauchy–Schwarz and sum_(j<=2N) p_j²=O(log² N). For low centers both neighbors are high, and eta² sum_(j<=2N)p_j=O(N^(−1/2)(log N)^(3/2)). Thus uniformly on bounded polydisks in the marking variables,

    log E prod_i z_i^U_(n_i)
      = sum_i mu_(n_i)(z_i−1) + O_r(N^(−1/2)(log N)^(5/2)).

The first correction mu_n=lambda log n−2lambda log 2+o(1) is the inherited weighted beta integral. This argument allows cycles of three or more matching colors: it does not extend pairwise path transfer by assuming every component remains a path.

## From coefficient extraction to the maximum

Take positive saddle radii z_i=k_i/mu_(n_i) for k_i bounded above and below by positive constants times log N. On the corresponding circles, the error in the joint generating function is O_r(N^(−1/2)log^(5/2)N) times the Poisson product at the positive radii. Cauchy and Stirling therefore give relative error o(1) for every joint point probability, uniformly for those counts (the point-mass loss is only O_r(log^(r/2)N)). The same is true for joint upper tails at the chosen threshold: cut all sums above C_r log N, where the marginal Chernoff bound is o(N^(−r)); lower tails can similarly drop a bottom region below a small positive multiple of log N, or use coefficient extraction for bounded radii down to zero. More explicitly the Cauchy relative loss for k_i>=0 is O(prod sqrt(k_i+1)); for k_i=0 use radius zero by taking the constant term directly.

The single upper-tail probability at n/N=y is uniformly

    (1+o(1)) N^(−1) (y/4)^(x−lambda) exp(−a u)
              / [(1−lambda/x) sqrt(2 pi x)].

Indeed expand the Poisson rate at k=x L, mu=lambda L: the derivatives are a and 1−x/lambda. The half-log threshold exactly cancels the Stirling prefactor. Summing over n gives the integral, and the analogous product over every fixed list of sums gives all factorial moments. This proves the Poisson law and its lattice maximum statement. It concerns only the independent sampling model, not the existence of a dependent set solving Erdős #66.
