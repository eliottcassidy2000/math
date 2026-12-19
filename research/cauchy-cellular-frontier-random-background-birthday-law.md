# Random background clocks change the singleton frontier loss to q^(-1/4)

The [fixed-background alphabet census](https://github.com/eliottcassidy2000/math/blob/e541507cf8e8b85de2f06050848b31b8b9ed69c4/research/cauchy-cellular-automaton-outer-frontier-arbitrary-alphabet.md) has one-front loss of order q^(-1/2). If the whole truth table is instead uniform, with no requirement that the background 0 be fixed, the loss is larger. For every radius R≥1,

    Pr(right outer-front failure) ~ B q^(-1/4),
    Pr(at least one outer-front failure) ~ 2B q^(-1/4),
    B = sqrt(π/2) · (2/3) · 2^(1/4) Γ(5/4).

Only the outermost ray of a public singleton is tested. There is no inference about a fixed center.

## Exact conditional law

The homogeneous rows form a uniform random map on the q background symbols. Let μ be its preperiod from 0 and p its period. Condition on this background clock. At any background value b, the nonhomogeneous extreme rows of the form (a,b,...,b) for a≠b have independent uniform outputs. The left-front family is disjoint, as are different b families: the extreme slot is unique because 2R+1≥3. Thus conditional on the background clock the two front survival events are independent, with identical probabilities.

During the μ distinct transient background visits every extreme row queried is fresh, so survival costs a factor (1−1/q)^μ. In the p-periodic regime, a state is a phase plus one of N=q−1 deviations from the current background. Every fresh state query fails with probability 1/q. Conditional on not failing, it gives an independent uniform deviation at the next phase. If a pair (phase,deviation) repeats first, the orbit cycles without ever failing. In an auxiliary experiment pre-sample the independent uniform survivors, starting with any fixed deviation, and let J be the index of the first repeated phase/deviation pair (first observation has index zero). The exact conditional survival probability is

    (1−1/q)^μ E[(1−1/q)^J | p].

For c_j(t) the multiplicities of the p successive phases among observation indices 0,…,t, the conditional tail is
Pr(J>t | p)=∏_(j=0)^(p−1) (N)_(c_j(t))/N^(c_j(t)).
A fixed first deviation has the same collision probabilities as a random one. The original query process uses exactly J fresh outputs if it survives to the repeat, explaining the exponent.

## Two birthday scales

For p on the scale √q, at t=x√(q p), each phase has about t/p observations. Expanding the falling factorials gives Pr(J>t | p)→exp(−x²/2). Indeed Σ c_j(c_j−1)=(t+1)²/p−(t+1)+O(p), and the total error from the next log term is O(Σ c_j³/q²)=o(1) on this scale. These estimates hold uniformly when p/√q stays in a compact subinterval of (0,∞). For domination at all p≤q, the same factorial product is bounded by exp(−t²/(4q p)) once t≥2p, by the quadratic lower bound on Σ c_j(c_j−1). In particular EJ=O(√(q p)) and EJ²=O(q p) with absolute constants. Consequently EJ/√(q p)→sqrt(π/2) on the compact p-scale.

The homogeneous random-map trajectory itself has first repetition time divided by √q tending to a standard Rayleigh variable Z, from the ordinary distinct-sample product. Conditional on that first repetition time, the old index hit is uniform among the previously visited states. Hence p/√q converges to ZU with U uniform on [0,1] independent of Z. The distinct-sample Gaussian upper tail gives uniform integrability of all fixed moments of (μ+p)/√q. The bound on EJ then allows the compact restrictions on p/√q to be removed, yielding

    q^(−3/4) E J → sqrt(π/2) E sqrt(ZU)
                 = sqrt(π/2) (2/3) 2^(1/4) Γ(5/4).

The mean background preperiod is O(√q), negligible on the q^(3/4) scale. Expanding 1−(1−1/q)^(μ+J) has error O(E(μ+J)²/q²)=O(q^(−1/2)). Finally, conditional independence of the two fronts and the same second-moment estimate make the probability both fail O(q^(−1/2)), negligible relative to q^(−1/4). The change of exponent comes from repeating a deviation at the *same* phase of a background cycle of typical length √q.
