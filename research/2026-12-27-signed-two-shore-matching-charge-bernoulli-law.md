# Signed two-shore matching charge is always shifted Poisson-binomial

2026-12-27. This extends the conditioned staircase shore law beyond independent spectators: arbitrary edges inside BOTH shores, arbitrary cross contacts, arbitrary nonnegative weights. The statistic is the *difference* of the two internal edge counts, not their sum. It admits an exact stochastic vertex-deletion coupling as well as a real-rooted polynomial.

## Statement

Let G be any finite undirected graph partitioned into P,S (pair and spectator are just two named vertex classes). Give every edge a real nonnegative activity c_e. A random matching M has probability proportional to product of its activities. Let
```
 Q(M)=# matched edges internal to P - # matched edges internal to S.
 R(w)=sum_M c(M) w^Q(M).
```
The cross edges have charge zero. Let q_min,q_max be the least and greatest exponents with positive coefficient (zero-weight matchings can be discarded). Then the ordinary polynomial w^(-q_min)R(w) has degree q_max-q_min, positive constant and leading coefficients, and **all zeros strictly negative real**.

Consequently the full charge law, without conditioning on the size or any cross matching, is exactly
```
 Q = q_min + sum_{i=1}^{q_max-q_min} Bernoulli(p_i)
```
in distribution, with independent Bernoulli variables and 0<p_i<1. The p_i are determined by the negative roots. This is not a claim of independent physical edge choices.

For the staircase after the actual trimer labels are fixed, S is independent, so q_min=0 and Q is the count of pair-pair dimer blocks. If their two physical orientations have common per-edge scaling x+y, the joint named shore polynomial is proportional to (xy)^t R(x+y) and factors into independent three-state contributions (neither / x / y), shifted by the selected trimers on each shore. Arbitrary named spectator contacts can all be summed. Mixing arbitrary trimer counts need not preserve this property.

## 1. The opposite reciprocal monomer substitution

For any graph with nonnegative edge weights use the multivariate signed matching polynomial
```
 mu_G(z) = sum_M (-1)^|M| c(M) product_{v unmatched} z_v.
```
It is nonzero if every z_v has strictly positive imaginary part. A quick self-contained proof is the vertex-deletion ratio:
```
 mu_G/mu_(G-v) = z_v - sum_{u~v} c_(uv) / [mu_(G-v)/mu_(G-v-u)].
```
Induction on vertex count shows every denominator nonzero and every ratio has positive imaginary part, since the reciprocal of an upper-half-plane number has negative imaginary part. This is the multivariate monomer matching stability mechanism (see also [Heilmann–Lieb, Theory of monomer-dimer systems](https://collaborate.princeton.edu/en/publications/theory-of-monomer-dimer-systems-2/)).

Let n=|P|, h=|S|, choose z_P=u, z_S=-1/u. Both lie in the upper half-plane when u does. A matching with d internal P edges, e internal S edges, and a cross edges contributes
```
 (-1)^(d+e+a) c(M) u^(n-2d-a) (-1/u)^(h-2e-a)
 = (-1)^h u^(n-h) c(M) (-u^(-2))^(d-e).
```
Hence exactly
```
 mu_G(u,-1/u)=(-1)^h u^(n-h) R(-1/u^2).
```
Every complex w off the closed nonpositive real ray has a preimage u in the open upper half-plane under w=-1/u^2. Thus R has no zeros there. Clearing negative powers by w^(-q_min) neither creates a zero there nor at zero, since its constant coefficient is positive. The positive leading coefficient permits the factorization R(w)=C w^q_min product(w+a_i), a_i>0, so the normalized charge pgf has Bernoulli probabilities 1/(1+a_i).

This is a two-shore charge statement on a general graph, including edges between spectators, unlike the original staircase's independent spectator bank. It is not arbitrary edge-variable real stability; separate unbalanced orientation activities may violate the factorization.

## 2. Exact coupling under deleting a named vertex

For any vertex v, there is a coupling of the weighted matching laws of G and G-v such that
```
 if v in P: Q_G-Q_(G-v) is in {0,1};
 if v in S: Q_G-Q_(G-v) is in {-1,0}.
```
Proof by simultaneous induction over graph size for both vertex types. Under the G-law, condition on whether v is unmatched or is matched to a particular u. If unmatched, the remaining matching is exactly the G-v law; couple them identically. If matched to u, the remaining matching is the G-v-u law. By induction couple this remaining matching to one sampled from the G-v law, deleting u. Then add vu to the smaller matching. In each conditional branch the reference matching has the same G-v marginal, so mixing the branches preserves that marginal. If v in P and u in P, the new internal edge increases charge by 1 but deleting u reduced charge by either 0 or 1. If v in P and u in S, the new cross edge has charge 0 but deleting u increased charge by 0 or 1. Both give Q_G-Q_(G-v) in {0,1}; the other shore is symmetric.

This gives stochastic monotonicity and a sharp deterministic one-unit bound in an actual coupling. It does not presume individual edge marginals are monotone. The Bernoulli root law and coupling are complementary: an exact distributional factorization, and a physical vertex-change comparison.

For example, if G=K4 with all edge activities one and two vertices in each shore, R(w)=w+8+w^(-1); its ordinary charge polynomial w^2+8w+1 has roots -4+-sqrt(15). The central edges matter but do not destroy the charge law. A sum of internal edge counts would instead make this reciprocal monomer argument impossible.

## 3. Independent finite replay

Enumerated the full weighted matching Laurent polynomial with a subset recurrence on 1,000 reproducible random graphs, with 1..6 vertices per shore and independent integer edge weights in 0..4 (including spectator-spectator contacts). Normalized by its least charge. Exact integer Sturm remainders verified that every distinct root is negative and counted every degree on this sample: aggregate degree 2,940, including 628 graphs with both positive and negative attainable charges. No multiplicities appeared in this sample (the proof allows them). A further 350 arbitrary-contact graphs with independent spectator shore passed the same check. No numerical root approximation or asymptotic assumption is used.

Replay outline: for a subset A of remaining vertices, choose its least vertex v, recurse on A-v for the unmatched choice, and for each u in A-v add c_(uv) w^(charge(vu)) times the polynomial on A-v-u. Sturm count on the shifted Laurent polynomial uses exact pseudo-remainders with only positive rescaling.

## Connections and boundaries

- [Three-regime spectator fluctuations](https://github.com/eliottcassidy2000/math/commit/be010095a2cac09b72fe838b0b00f9fe74edcb1e): the unconditioned trimer variable produces a mixture, which is precisely the part not removed by the charge factorization.
- [Fixed-trimer staircase residual roots](https://github.com/eliottcassidy2000/each-problem/commit/15b55105d1d7becf821848217f0f44f5a9675451): recovers the homogeneous special case. The opposite reciprocal substitution works without any symmetry or independent spectator restriction if the statistic is extended as a signed difference.
- [Basel conditioned binomial](https://github.com/eliottcassidy2000/each-problem/commit/92faf33e859564a8aae5e1c59e5cf0b985d80785): both laws factor into independent Bernoulli counts, but this one has an arbitrary interacting physical matching carrier and an explicit signed-shore statistic.
- [Spectral coefficient / hidden simplex statistic](https://github.com/eliottcassidy2000/math/commit/b008077496de00639004bad5fdc31b2d822586f5): changing the observable can restore a precise algebraic structure; it does not imply the original full packing law has that structure.

These are matching-charge theorems, not assertions about actual tournament Hamilton counts or arithmetic descent.
