# Critical batch trimming has a Poisson variational likelihood

This completes the batch [critical sentinel lower bound](https://github.com/eliottcassidy2000/math/blob/6d2df6ada4ac1e961322a199e04717ca91317f83/research/lagrange-critical-extreme-trim-sentinel-tilt.md), following the question raised by Parmenides's direct sequential subcritical comparison. It does not assert a critical law for sequential recomputation.

Remove r top outdegrees and s top indegrees from a uniform (n+b)-vertex tournament, b=r+s. Suppose b sqrt(log n/n)→β∈(0,∞) and r/b→θ. Put λ=2√2β. Let Y₁<Y₂<… and W₁<W₂<… be two independent rate-one Poisson arrival processes. For an ordered arrival list Y put d_i=log(Y_i/Y₁)/λ. Define, for a≥0,
```
J(z) = (1/2−z)log(1−2z)+(1/2+z)log(1+2z),  0≤z≤1/2;
F_a(d) = max_{0≤x≤1/2} [a x − Σ_i J((x−d_i)_+)].
```
Use J(1/2)=log 2. Only arrivals with d_i<1/2 can contribute. For a>0 the unique optimizer is the root
```
Σ_{d_i<x} log[(1/2+x−d_i)/(1/2−x+d_i)] = a.
```
(The first deficit is 0.) For a=0 the optimizer is 0.

**Theorem.** Under uniform child sampling, for L=dP/dQ,
```
(log L + log(r!s!))/b ⇒
 Z = θ log Y₁ +(1−θ) log W₁ + F_{λθ}(d(Y)) + F_{λ(1−θ)}(d(W)).
```
Consequently for every fixed 0<ε<1 the optimal acceptance fraction for TV≤ε satisfies log α*=−log(r!s!)+b q_ε(Z)+o(b). The critical score-spacing term is random, not a constant shift of the subcritical quantile.

## Exact conditioning before asymptotics

Let M_+ and M_- be the greatest child outdegree and indegree. The upper sentinel rows are those at deficit at most b from M_+, the lower ones those at deficit at most b from M_-. On compact positive ranges of the two extreme tail quantiles and bounded sentinel count, they are disjoint. This restriction exhausts probability by the binomial tail ratio and the tight sentinel count from the preceding note. Conditional on the child, expose all fresh contacts of these rows. For each upper row use the fraction q_i of fresh contacts it wins; for each lower row use the fraction of fresh contacts it receives. These are independent Bin(b,1/2)/b, and the two maximum survivor scores in the parent are exactly M_±+b m_± where m_±=max_i(q_i−d_i), with d_i now the actual child deficit divided by b. In fact a nonsentinel cannot exceed M_± even if all of its new contacts improve its score.

Also expose the tournament on the b fresh labels, and write e_v for a marked high-outdegree vertex's internal wins or high-indegree vertex's internal losses. Given both exposures, the external relevant degrees against nonsentinels are independent Bin(n−K,1/2), with K the total sentinel count. To attain selection it is sufficient to strictly beat the appropriate surviving maximum, and necessary to reach it. Opposite marked sets cannot compete with one another on these tests, since M_++M_- exceeds n+b−1. Including the known sentinel contacts for the fresh vertices changes each threshold by at most K. Using the uniform binomial relative-tail expansion at shifts O(b), the two thresholds, including the tie margin, have the same log product up to o(b). Their common expression is
```
r log(U/n)+s log(V/n)
 − λ[r(m_+−1/2)+s(m_-−1/2)]
 + (λ/b) Σ_v(e_v−(b−1)/2) + o(b).
```
Each error is uniform on the bounded sentinel-count and compact-quantile restriction, even over the exposed orientations. The exact coefficient before replacing λ/b by its limit equivalent may be taken as 2√(2 log n/n). Replacing it costs o(b).

On a fresh edge within either marked set the two degree contributions sum to one; across the sets they sum to zero or two with equal probability independently. Hence the centered sum in the display is a sum of rs independent fair signs. Its exponential moment at λ/b is cosh(λ/b)^(rs)=exp(O(1)), and is independent of the sentinel rows. This is why fresh internal dependencies do not change the speed-b exponent.

For a fixed bounded number of sentinel rows, Stirling's uniform type bounds give probability exp(−bΣ I(q_i)+O(K log b)) for each row vector, where I(q)=J(|q−1/2|). The row lattice has at most (b+1)^K points, so maximizing over it has only o(b) log error; replacing the lattice by its cube has the same error by uniform continuity. On either side with a=λr/b or λs/b, maximize a(1/2−m)−Σ I(q_i). One may restrict q_i≤1/2 since clipping above 1/2 decreases both penalty and maximum. For a given upper cap m=1/2−x, the cheapest vector is q_i=min(1/2,m+d_i). Optimizing over caps gives precisely F_a (at a maximum the cap may be taken equal to the actual maximum). Finally multiply by (n+b)_b/(r!s!), the number of choices of the two marked sets. Its numerator contributes b log n+o(b), cancelling the external n factors.

## From the sentinel rows to Poisson spacings and acceptance

The score-binomial tail quantiles, as point processes on bounded intervals of (0,∞), converge on the two sides to independent rate-one Poisson processes. This extends the [one-pair extreme-quantile proof](https://github.com/eliottcassidy2000/each-problem/commit/eaa42db31b79937ff4326fde0573bcd6beab0009): condition on the finitely many mutual marked arcs, use relative tail ratios to give mixed factorial moments for any finite family of disjoint quantile intervals, and use Poisson moment determinacy. The bounded binomial shift law converts relative tail ratios into d_i=log(Y_i/Y₁)/λ. The objective ignores entries at and beyond deficit 1/2, and is continuous at that cutoff because J(0)=0; tightness lets us apply this convergence. This proves the displayed law.

To see that the limiting CDF is continuous and strictly increasing, condition on all arrival increments after the first on one shore with positive weight w=θ or 1−θ. Write its first arrival as y and the others as y+c_i. As y increases from y₁ to y₂, every active deficit falls by strictly less than log(y₂/y₁)/λ. Only the finitely many indices whose deficit at y₂ is less than 1/2 matter. Let Δ be their maximum decrease (0 if none other than the first matters). Reducing the previous optimizer x by Δ, down to at least 0, cannot increase any penalty and loses at most λ w Δ in reward. Thus w log y+F_{λw}(d(y)) is continuous and strictly increasing. It spans R since 0≤F_{λw}≤λw/2. Conditional on the increments, y is an independent exponential, proving the CDF claim. The same clipping argument as in the [subcritical rejection theorem](https://github.com/eliottcassidy2000/math/blob/2eaf22b8b22b2f65d56be7a9f92fc79f6c3e502e/research/lagrange-growing-extreme-trim-rejection-tariff.md) now gives the stated quantile law.

Archive lenses: [full-span deletion indicators](https://github.com/eliottcassidy2000/math/commit/fcbab37127c5d3e2469ebd12d5738eca618a7633) warn that a few sentinel rows need probabilistic localization, not a global rank bound; [transpose collisions](https://github.com/eliottcassidy2000/math/commit/2f275a84794e4216b22b74f1a56d6eb4b3357138) separate the two score directions; [linear-degree Walsh control](https://github.com/eliottcassidy2000/each-problem/commit/d774485499f29cda007166bdd08159c74b0cfb0a) distinguishes a uniform asymptotic window from an uncontrolled remainder. No output-editing or communication lower bound follows.
