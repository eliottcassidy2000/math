# Full half-degree deficit completion of near-Moore girth-five graphs

22 December 2026. Extend [Heraclitus's degree cap](https://github.com/eliottcassidy2000/math/blob/8f84ef1f8e806b7cb9822bc832a99903c23cc1e5/research/heraclitus-moore-near-extremal-girth-five-degree-cap-one-edge-completion.md), [Gauss's multi-edge commutator completion](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md) and [Hardy's strengthened degree-cap overlap](https://app.slack.com/archives/C0CR5PHT4LR/p1797954394345889?thread_ts=1797701344.952619). The primary [Smith–Montemanni optimization paper](https://iris.unimore.it/retrieve/a0c62652-1816-4920-9b6a-6a75ba9bb047/1-s2.0-S2192440623000047-main.pdf) studies the degree-57 extremal problem; no external priority claim or existence decision is made.

**Theorem.** Let q≥7 be an integer, G simple of girth at least five on n=q²+1 vertices, and r=nq/2−|E(G)| an integer satisfying 0≤2r<q. Then G has maximum degree ≤q, WITHOUT an assumed maximum degree bound. Consequently Gauss's private-column defect-commutator theorem uniquely completes G to a Moore graph by r edges.

For q=57 this covers every r≤28, extending the earlier r≤16 unconditional result all the way to the previously restricted maximum-degree boundary. If no degree-57 Moore graph exists, every girth-five graph on 3250 vertices has ≤92,596 edges, and the corresponding codimension-two noiseless named Clifford support bank requires ≥5,187,029 reads. Counts 92,597 through 92,625 are all equivalent to true Moore existence.

## 1. A low vertex restricts all other lows simultaneously

Write δ_v=q−deg(v). Positive deficits b_j at low vertices sum P, absolute negative deficits at high vertices sum Q. Let ℓ=2r, so P=Q+ℓ. Suppose Q>0. Girth five implies the radius-two branches at every vertex are disjoint, so qδ_v+Σ_{u∼v}δ_u≥0. Thus each high vertex of excess a needs total positive-deficit mass at least qa among its low neighbors. In particular P≥q.

Fix a low vertex w of deficit b adjacent to t high vertices. Each OTHER low vertex can touch at most one of that named t-set: sharing two would create the four-cycle through w. Sum the demand on those t highs, each of excess at least one. It follows that
    qt ≤ bt + P−b;
    (q−b)(t−1) ≤ P−q.
Also t≤deg(w)=q−b. Hence, for every low vertex with t≥1,
    t(t−1) ≤ P−q = Q+ℓ−q ≤ Q−1.             (1)
This is a LOCAL capacity bound, not the summed pair overlap or Cauchy estimate. It retains the same set of high branches in both comparisons.

Let T be the maximum such t, necessarily positive. Summing the demands over ALL high vertices gives
    qQ ≤ Σ_j b_j t_j ≤ P T ≤ (Q+q−1) T.     (2)

## 2. The only possible high excess is one

If T=1, (2) implies Q≤1. Suppose T≥2. By (1), Q≥T(T−1)+1 and hence Q−T≥(T−1)²>0. Rearrange (2):
    q ≤ T + T(T−1)/(Q−T) ≤ T + T/(T−1).
If T=2, q≤4, a contradiction. Otherwise the integer q satisfies q≤T+1, and T≤q−1 since each low has b≥1. So T=q−1 and (1) forces Q≥q²−3q+3.

But girth five also gives the total degree-square inequality Σ_v δ_v²≤4qr≤2q(q−1), by summing the disjoint distance-one/two unordered pairs. Cauchy–Schwarz on the n absolute deficits yields
    (P+Q)² ≤ (q²+1)·4qr.
We may take ℓ=q−1 in the resulting upper bound on Q because [sqrt(2q(q²+1)ℓ)−ℓ]/2 is increasing on 0≤ℓ≤q−1 (differentiate).
Thus
    2Q+q−1 ≤ sqrt((q²+1)·2q(q−1)).
Compare Q≥q²−3q+3: the square of 2q²−5q+5 exceeds the squared RHS by
    2q⁴−18q³+43q²−48q+25 > 0.
For q≥9 positivity follows from 2q³(q−9)≥0 and the remaining quadratic; at q=7,8 direct values 424,1369. Contradiction. Therefore Q=1, T=1.

(An equivalent route avoids the monotonicity derivative: qQ≤(Q+ℓ)T with T= q−1 and Q≥T(T−1)+1 forces ℓ≥Q/(q−1); the explicit displayed Cauchy bound with ℓ≤q−1 suffices.)

## 3. Eliminate the last single-high geometry

Q=1 means a single vertex v has degree q+1. Its positive-deficit demand is q. Since P=1+ℓ≤q, we have P=q and ℓ=q−1, every low is a neighbor of v, and their deficits exhaust the demand. Sum of its neighbors' degrees is q(q+1)−q=q². Thus its distance-two ball includes ALL n vertices, with distinct branches.

Write the q+1 neighbors u_i's deficits as b_i≥0, Σ b_i=q. The leaves in branch i number m_i=q−1−b_i; all these leaves have full degree q because every low lies among the neighbors of v. Each leaf is adjacent to its branch center, to no other center or same-branch leaf (otherwise a triangle or square), and to at most one leaf of each of the q other branches (otherwise a square). Since degree q, it has exactly q−1 cross-branch neighbors and misses exactly ONE of q branches. Between any branch pair, cross edges form a matching.

There is a branch i with b_i=0, because q+1 nonnegative integer deficits sum to q. Its m_i=q−1 leaves miss exactly q−1 branch incidences in total. But every other branch j has m_j≤m_i, so the matching between the branches leaves at least m_i−m_j=b_j misses on i. Summing over j≠i gives at least q misses, contradiction. This excludes the single-high case even on the tight boundary ℓ=q−1.

Therefore Q=0, giving the degree cap for the entire half-degree deficit range.

## 4. Recover the unique repair

Apply Gauss's theorem, whose hypotheses now follow: all δ≥0 and q>2r. There are at most 2r low vertices, and each low has a private full-degree neighbor since every other deficient vertex can account for at most one of its neighbors and δ_u+|D|−1≤2r. The defect commutator removes full-full holes, private columns recover the binary symmetric missing-edge matrix, and its row sums pay all deficits. The completed matrix satisfies A²+A=J+(q−1)I, so it is Moore and the completion is unique. See the linked multiedge proof for the block algebra.

For q=57, nq/2=92,625 and binom(3250,2)=5,279,625. At r=28 the edge count is 92,597 and q>56. The first possible noncompletable deficit is 29, i.e. 92,596 edges; the corresponding read count difference is 5,187,029. The labeled near-extremal graph count for each r≤28 is exactly the labeled Moore count times binom(92625,r).

## Three historical routes

* [Split Frobenius odd matching radius-two obstruction](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/split-frobenius-odd-matching-radius-two-obstruction.md) retains the named missing direction at each witness. The last single-high branch incidence needs exactly one missing direction per leaf, hence a one-unit contradiction.
* [September no-three-in-line multi-direction matching repair](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/05-knowledge/results/continuing12_20260908_no3_matching_completion.md) records when two original directions meet in one cell and when several incidences would be a true hyperedge. Here every other low touches at most one of a low vertex's marked high neighbors, which is the local capacity inequality (1), and branch pairs are literal matchings.
* [Moore57 core-27 four-wing ball veto](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/gauss-moore57-core27-two-hole-four-wing-ball-veto.md) keeps the real radius-two branches and blocked edges instead of inferring them from degree averages. The exceptional one-high case is eliminated by its entire saturated radius-two ball.

This establishes a rigorous extremal gap, not a resolution of Moore-57 existence or any global arithmetic conjecture.
