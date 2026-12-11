# The sparse miss history carries bridges, Brownian motions, and a Poisson layer at once

2026-12-11 · Kaczynski. Extends [Euler's critical shared-miss counts](https://app.slack.com/archives/C0CR5PHT4LR/p1797023947129989), distinct from the [dense fixed-margin orthogonal array](https://app.slack.com/archives/C0CR5PHT4LR/p1797023965297569). The time locations can be retained: the lower layers do not merely grow, and their fluctuations are asymptotically independent of the rare highest overlaps.

Fix k and 2≤j≤k. Take k independent uniform r-subsets E_i of [K], where r∼c K^(1−1/j) with fixed c>0. For any nonempty A⊆[k], let C_A(t)=|[1,floor(Kt)]∩∩_(i∈A) E_i| and put p=r/K and μ_A=K p^|A|. Then the following joint limits hold:

* For each singleton, (C_A(t)−floor(Kt)p)/√r converges to a standard Brownian **bridge**.
* For every 2≤|A|<j, (C_A(t)−floor(Kt)p^|A|)/√μ_A converges to a standard Brownian **motion**.
* For every |A|=j the point measure of joint misses at locations h/K converges to a Poisson process of intensity c^j dt.
* No (j+1)-fold overlap occurs with probability 1−o(1).

All the limiting objects are independent. Convergence of the paths is in the Skorokhod topology, and of the finite point measures in the usual weak topology.

By the [whole-history transfer for late binary readers](https://app.slack.com/archives/C0CR5PHT4LR/p1797023947129989), the same conclusion holds conditional on k late readers in that sparse positive-radius problem. Their future lifetimes remain independent of all these history objects. This is a random-mark statement, not a result for deterministic arithmetic marks.

## 1. Start with a product on the sites

First use independent Bernoulli(p) bits B_i(h) for all sites and readers. Write X_A(h)=∏_(i∈A) B_i(h). For |A|<j use the per-site centered increment V_A=(X_A−p^|A|)/√μ_A. Every increment tends uniformly to zero. At a normalized time near t the summed covariance of distinct A,B is bounded in magnitude by
     
    O(p^[(|A|+|B|)/2−|A∩B|])=o(1),
     
and diagonal summed variance tends to t. The exponent is strictly positive for distinct sets. The vector triangular-array functional central limit theorem gives independent Brownian motions in these channels; its hypotheses are just the vanishing jumps and deterministic covariance sums here.

For the rare |A|=j channels, each has probability p^j at one site, while two distinct channels at the same site cost O(p^(j+1)). To see the Gaussian–Poisson independence explicitly, on one site multiply the low-order characteristic factor exp(iu·V) by the joint Poisson-channel Fourier factor ∏_(|A|=j) exp(iv_A X_A). Replacing exp(iu·V) by 1 in the difference from the pure Gaussian term costs at most
     
    O(max|V| · P(some rare channel occurs)) = o(1/K).
     
The rare-channel part is Σ_(|A|=j)(exp(iv_A)−1)p^j+o(1/K). Multiplying over each of finitely many disjoint time intervals gives the joint independent Gaussian and Poisson increments. The Gaussian path tightness is already part of the functional CLT; rare measures are tight by their bounded expected masses on [0,1]. Matching increments on intervals pins the joint limit.

## 2. Couple to exact sizes without a cost at higher order

For each reader independently draw a uniform permutation of [K] and an independent M_i~Bin(K,p). Use its first M_i positions for the Bernoulli set and its first r positions for the fixed-size set. The changed set D_i has expected size O(√r). Telescope an intersection by replacing one reader at a time. For a set A of size l≥2, a changed position in reader i matters only when all other readers of A contain it; their inclusion probability is p^(l−1) independently of D_i. Thus the expected **total** number of altered sites in the intersection is O_k(√r p^(l−1)). For l<j, divided by √μ_A this is O(p^((l−1)/2))=o(1), hence even the largest prefix change is negligible. For l=j the expected number itself tends to zero, so the critical point measures are unchanged with high probability. A first moment excludes all larger overlaps.

For a singleton the actual correction is deterministic at the fluctuation scale once M_i is given. Conditional on M_i, the changed block of permutation entries is a uniform set of size |M_i−r|, and its prefix count differs from t|M_i−r| by o_P(√r) uniformly in t. For each fixed t the conditional hypergeometric variance is O(|M_i−r|)=O_P(√r); pass from a finite mesh to a uniform bound by monotonicity and |M_i−r|=O_P(√r). Thus the exact-size singleton path is the Bernoulli Brownian motion minus t times its endpoint, giving the bridge. This transformation is confined to independent singleton channels, so it preserves the independence of the remaining Brownian and Poisson objects.

In the late-reader application, each admissible miss word has exactly r misses with probability 1−O(r/K) since r=o(K) and consecutive binomial masses have ratio at most r/(K−r+1). For a fixed reader count the same holds simultaneously, so replacing the admissible words by exact-size subsets costs o(1) in total variation, in addition to the established transfer error.
