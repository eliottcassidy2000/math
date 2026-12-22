# Erdős #25: quenched tail zero-one rigidity and zero-density thinning

The [half-pressure reduction](https://github.com/eliottcassidy2000/math/blob/42df66298cfbcc5988a32449980ea621f4235629/research/erdos25-single-thinning-annealed-joint-multiplicity-rigidity.md) and [Hardy's Haar-adapted mismatch envelope](https://github.com/eliottcassidy2000/math/blob/cd89ada0929c09b760927e3fe9c077ebf38fafb1/research/hardy-erdos25-haar-adapted-pressure-mismatch-envelope.md) are annealed statements. Here a genuine escaped hit on the original Haar survivor set is proved to survive independent thinning **almost surely**, not just with positive probability. Infinite multiplicity escape admits a substantially sparser reduction.

## Setup

For distinct positive moduli q, take one congruence cylinder C_q in the profinite integers. Let U_K be their union for q<=K, U their full union, B_K its finite-prefix complement. Let D_R be the activated union of a retained set R of rows, i.e. n lies in D_R iff some retained q<=n has n in C_q. Write U_R for the corresponding full Haar union, h_X for normalized harmonic counting, and

    Delta(R) = limsup_X h_X(D_R) - mu(U_R).
    Delta = Delta(all rows).
    T(R) = lim_(K->infty) limsup_X h_X(D_R intersect B_K).

The outer limit in T exists by monotonicity. The prefix density argument gives Delta(R)>=0. More importantly,

    0 <= T(R) <= min(Delta(R), Delta),  T(all)=Delta.

Indeed T(R)<=T(all) by inclusion. For fixed K, h_X(D_R intersect U_K) has liminf at least mu(U_R intersect U_K), because each finite retained prefix has its exact harmonic density, and the activation delay discards only finitely many integers. Combining with the limsup on B_K gives
Delta(R)>=T_K(R)-mu(U_R minus U_K). Let K go to infinity. For all rows D_all intersect U_K coincides with U_K on n>=K, so T_K(all)=limsup h_X(D_all)-mu(U_K).

This localization is essential: Delta(R) itself need not be invariant under a change to finitely many retained rows.

## 1. Almost-sure retention of an escaped hit

Independently retain each modulus q with probability p_q>=p>0. T is measurable and unchanged by altering finitely many retention bits: beyond the largest altered modulus their cylinders are excluded by B_K. Thus T is measurable with respect to the tail sigma-field of the independent marks. Kolmogorov's zero-one law implies that T is an almost surely constant random variable (apply the law to rational threshold events).

For every finite K and every n in D_all intersect B_K, there is at least one active witness, so its probability of being retained is at least p. Consequently

    E h_X(D_R intersect B_K) >= p h_X(D_all intersect B_K).
    E limsup_X h_X(D_R intersect B_K) >= p T_K(all).

The second inequality is reverse Fatou on bounded functions. Dominated convergence in K yields E T(R)>=p Delta. As T is almost surely constant,

    Delta(R) >= T(R) >= p Delta     almost surely.

No independence between *integer hits* is asserted. Only the row marks are independent. In particular if any instance has positive upper excess, almost every fair coin thinned instance has positive upper excess at least half as large. Independently color all rows into countably many colors with positive probabilities p_i summing to one. Almost surely EVERY color is a disjoint subfamily with upper excess at least p_i Delta (countable intersection of full-probability events).

There is a sharper version. Use the compact joint limits nu of (x,V) from the half-pressure theorem. For fixed K, the test (1-(1-p)^v) 1[x in B_K] is continuous on the compact space, with the value 1 at v=infinity. Along the corresponding subsequence,

    E T_K(R) >= integral_(x in B_K) [1-(1-p)^v] dnu.

Let K increase. Therefore

    T(R) >= sup_nu integral_(W=0) [1-(1-p)^v] dnu    a.s.

(The value T is a deterministic constant for the chosen probabilities, so taking the supremum of the deterministic inequalities requires no uncountable intersection.) For p=1 this recovers Delta. This is different from Hardy's penalty on all finite Haar layers: we deliberately retain only W=0, where finite row changes cannot hide the discrepancy.

## 2. Zero-density thinning of infinite escape

Suppose one joint limit has beta=nu(W=0,v=infinity)>0. Then for EVERY epsilon in (0,1) there exists a deterministic independent retention profile 0<p_q<=epsilon, p_q->0, such that almost surely T(R)>=beta. In particular the retained rows have relative counting density zero within the ordered original rows, yet their logarithmic upper excess is at least beta.

Proof: choose cutoffs X_j increasing along a subsequence giving nu, large enough that

    h_(X_j)({n in B_j : V(n)>=j^3}) >= beta - 1/j.

These are clopen tests for each fixed j, and their nu mass is at least beta. Define p_q=epsilon/j for X_(j-1)<q<=X_j, with X_0=0. All active witnesses at n<=X_j have retention probability >=epsilon/j. On the indicated event the probability that none survive is at most exp(-epsilon*j^2). For each fixed K, when j>=K, B_j is contained in B_K. Thus

    E limsup_X h_X(D_R intersect B_K) >= beta.

Pass to K=infinity and use the same tail zero-one argument. The profile tends to zero. In the enumeration of original rows the independent Bernoulli marks have mean counting fraction tending to zero. Their count variance up to N is <=N. Chebyshev plus Borel-Cantelli along squares N=m^2 gives almost-sure concentration of the counting fraction around its mean, and monotonicity between squares gives the same limit at all N.

If additionally W<infinity Haar-almost everywhere, the subfamily can be chosen to have arbitrarily small positive Haar union mass while retaining beta upper excess. Namely each p_q<=epsilon gives

    E mu(U_R) <= integral [1-(1-epsilon)^W] dmu -> 0  as epsilon->0.

Markov's inequality supplies a positive-probability small-Haar-mass event, intersecting the full-probability conclusions above. This needs no summability of the individual row masses. It generally does not give zero Haar mass (any nonempty row has positive mass).

## 3. What this changes, and what it does not

The finite multiplicity escape case survives constant-probability thinning almost surely; the infinite multiplicity escape case survives an adapted zero-density thinning without losing its beta contribution. This is a structural restriction on a hypothetical counterexample, not a construction. It remains necessary to rule out positive Delta in the first place. If a pressure failure occurs only on W>0, the original union might have Delta=0; the zero-one argument does not claim such a failure survives every thinning almost surely without first changing the base family.

## Archive mechanisms (distinct old sessions)

* [March S25g signed gap-pattern decomposition](https://github.com/eliottcassidy2000/math/commit/b8527e32fedc2e1f8ac234bef3e6b9615a1fa38e): the computation explicitly rejects factoring disconnected position sets as independent because they use one shared permutation. Likewise the integer-hit indicators here share row marks; reverse Fatou, not independence of hits, is the valid averaging step.
* [July S86 LRC desert localization](https://github.com/eliottcassidy2000/math/blob/18012009f98f47e576352d4c9495a87a6c11e4dd/03-artifacts/drafts/desert-localization-opus-S86.md): the actual per-cluster danger set is much smaller than an aggregate all-resonance table. The analogous exact localization is B_K, the survivor outside the *actual* original prefix, before taking the tail limit. No LRC rigidity claim is imported.
* [November THM-5127 W-polynomial heat flow](https://github.com/eliottcassidy2000/math/commit/7d5cf47d10b12cbd652bded653d645465faf6992): the noise operator samples actual elementary marks before measuring a nonlinear observable. The retained-union response is another exact noise average; the new ingredient here is a tail-invariant limsup which upgrades annealed information to quenched certainty.

The Principia Collatz notes' distinction between every finite word being attainable and one fixed infinite orbit is a useful parallel: a subsequence jointly realizing an infinite-multiplicity limit is required for the vanishing-retention construction. It is not a Collatz reduction and the principle does not imply an actual arithmetic escape.

Status: proved conditional structural implications for all distinct-modulus systems. Erdős #25 remains open.
