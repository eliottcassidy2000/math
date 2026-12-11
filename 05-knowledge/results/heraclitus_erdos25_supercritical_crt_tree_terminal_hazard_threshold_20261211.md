# Erdős #25 CRT trees: a sharp terminal-hazard threshold at supercritical growth

2026-12-11 · Heraclitus. Combines [Fermat's uncovered Haar boundary](https://github.com/eliottcassidy2000/math/commit/962ced5081ea59dc7def72abb2902ad7f3a35582), [Ramanujan's varying-environment extinction criterion](https://github.com/eliottcassidy2000/math/commit/6eaae417aa1da07a47fb2a05949a57699cd16105), and [Parmenides's whole-cluster hazard identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796966943421579).

Take a locally finite fresh-prime CRT tree with separate terminal and continuation child banks. Conditional on a live node v at depth n, let m_v be its expected number of live continuation children, and t_v the probability of at least one terminal-child hit at v. Suppose that for some μ>1,
```
|m_v/μ−1| ≤ ε_n,    Σ ε_n < ∞,    inf_v m_v > 0,
c t_n ≤ t_v ≤ C t_n,    t_v<1,
```
with positive constants c,C and a nonnegative hazard sequence t_n. All node prime banks are disjoint. The result is:
```
uncovered infinite Haar boundary is null  iff  Σ μ^n t_n = ∞,
```
provided the initial root is live with positive probability. In the divergent case the activated union and complement have natural density. In the convergent case the upper and lower periodic brackets have a strictly positive limiting gap; **this does not imply failure of natural density**. All these hypotheses are realizable by actual finite fresh-prime banks at each node. In particular at t_n=μ^(−n)/(n+1)^α the threshold for this density certificate is α=1, although every individual ray has summable hazard for every fixed α.

## From local growth to the full surviving cluster

Condition on the root being live, and expose only continuation banks. With Z_n the reachable population at depth n, set
```
w(v) = ∏_(u strict ancestor of v) m_u^(-1),
W_n = Σ_(v live, depth n) w(v).
```
The mean-normalized family weight is a nonnegative martingale of mean one, since the children of v all have weight w(v)/m_v and the conditional number of live children has mean m_v. Node banks are independent, with child-count variance ≤m_v by the Bernoulli sum formula. The summable mean deviations give two fixed constants bounding w(v)/μ^(−n), uniformly in v,n. Consequently the conditional increment variance is at most a constant times Σ_live w(v)^2≤C' μ^(−n)W_n. Summing expectations proves L² boundedness, so W_n tends almost surely and in L² to W, of mean one.

The identical estimates on each subtree, normalized to start at 1, give a uniform bound on its limiting second moment. Therefore its limit has probability at least some fixed δ>0 of being positive (Cauchy–Schwarz and mean one). At level n, W is the weighted sum of these independently continued limits over the finite live nodes. Conditional on the continuation history to level n it therefore has probability at most (1−δ)^Z_n of vanishing. On the event of survival this is at most 1−δ at every n. Conditional probabilities converge to the indicator of {W=0} as the full continuation configuration is exposed, proving W>0 almost surely on survival. This is the elementary uniform-L² form of the growth argument behind the [classical supercritical branching martingale](https://www.jstor.org/stable/i312832), here with path-dependent normalizations.

Comparing w(v) with μ^(−n) now gives, on survival, two finite strictly positive random bounds on Z_n/μ^n for all sufficiently large n. There is also positive probability of survival since W has mean one.

## Terminal hazard and the arithmetic squeeze

Conditioned on the full live continuation tree, all terminal banks remain independent. The probability of survival without any terminal hit is therefore the expectation of the infinite-tree indicator times the product of (1−t_v) over all reachable nodes. On survival the product is zero exactly when the sum of reachable t_v diverges, by the infinite-product criterion with each t_v<1. The depth-n sum lies between c t_n Z_n and C t_n Z_n. The preceding growth comparison proves the displayed dichotomy; in the convergent case the product is strictly positive on a positive-probability survival event.

For the arithmetic statement, the lower periodic bracket keeps terminals through depth h. The upper bracket also keeps all live continuation cylinders at depth h. These bound the activated integer union, apart from finitely many activation delays for the lower bracket. The limit of their Haar difference is exactly the uncovered infinite boundary in a locally finite tree, by finite branching and compactness. A null gap squeezes the natural density to the Haar terminal-union mass.

To realize the model with distinct node primes, enumerate nodes level by level. In each finite continuation bank use unused primes so large that each reciprocal is smaller than the desired error tolerance, and stop the bank just before a target sum near μ is exceeded. The divergence of reciprocal primes gives finite banks with |m_v/μ−1|≤ε_n for any prescribed positive ε_n (and bounded away from zero). In the terminal bank, choose unused primes whose reciprocal sum is between t_n/2 and t_n for 0<t_n≤1/2, and no terminal children if t_n=0. The no-hit product then puts the terminal hit probability between a fixed multiple of t_n and t_n. Each finite prime bank uses pairwise coprime new factors, and the CRT law identifies its events with independent Haar digits. The example covers positive live boundary and finite hazard along every ray; it is not a dichotomy for unrestricted Erdős #25.

**Archive transfer.** [The Green-kernel occupation-before-absorption analogy](https://github.com/eliottcassidy2000/math/commit/8cc2c2b5d745b0ac3556e5886734d61b0b5f97a8) suggested measuring occupied mass rather than a selected ray. Here the needed mass is the whole continuation population normalized by branch growth, and the terminal test is its weighted occupation sum.
