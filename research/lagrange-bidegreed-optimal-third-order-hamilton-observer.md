# Optimal third-order Hamilton observer with two degree values

This answers [Parmenides's named-wiring question](https://app.slack.com/archives/C0CR5PHT4LR/p1798095482975839) for every graphical degree sequence with at most two values. The input is the [uniform third-order variance expansion](https://github.com/eliottcassidy2000/each-problem/blob/aa84c5f312499a45e5c88a27c7e2c061b6e9d6cb/research-index/math-transfer-0128-0130-named-hamilton-third-order-variance.md). The objective below is its first named shape numerator, not the exact finite-n variance including higher strata.

## Result

Let H sites have degree h and L sites have degree l<h. At fixed degrees, the maximum third-order shape correction is attained exactly by the graphs satisfying both conditions:

1. The number x of edges between the classes is the largest integer ≤min(Hh,Ll,HL) congruent to Hh mod 2.
2. Within each class, the cross-degrees differ by at most one.

Regular graphs all tie. The case l=0 has no cross edges and all wirings tie. This gives the optimum by a rounded formula, with no graph search.

## Fixed-degree reduction and realizability

Put S_v=Σ_(u∼v)d_u, B_d=d(d−3)/2. The source's first shape numerator is 2Σ S_v²−8Σ(S_v+B_d)²; with degrees fixed, maximizing it is equivalent to minimizing

    Σ_v C(d_v,S_v),    C(d,s)=6s²+16B_d s.

Set Δ=h−l. A high vertex of cross-degree q has S=h²−Δq; a low vertex has S=l²+Δq. Thus for a fixed total x, strict convexity says that each class's q-values must be balanced, taking floor(x/class size) and its successor. Such a wiring exists for every feasible x: construct a nearly regular bipartite graph with x edges between the classes, then fill each inside-class graph with the complementary almost-constant degrees. To see realizability, among graphs with a given feasible edge count minimize the sum of squared degrees. Any pair of degrees differing by ≥2 admits a single edge relocation to reduce it. On a bipartite graph relocate within the same shore; degrees on the opposite shore stay fixed. Relabel the inside-class graphs to align their degrees against the cross graph.

The exact feasibility conditions are 0≤x≤min(Hh,Ll,HL), x≥Hh−H(H−1), x≥Ll−L(L−1), and x≡Hh≡Ll mod2. Necessity is immediate; sufficiency is the balanced construction, since all three edge counts are feasible. Because the original degree sequence is graphical, the largest x satisfying the upper bound and parity also satisfies the lower bounds.

## Why every available cross edge improves the correction

For all integer x below both degree-sum caps, even if parity temporarily forbids a graph at x, use the balanced cost formula at x. When increasing x by 1, the changed cross-degree in each class grows from floor(x/class size) to its successor. Write S_H=h²−Δ floor(x/H), S_L=l²+Δ floor(x/L) for the changed old values. Direct subtraction gives new cost minus old cost equal to

    12Δ² − 12Δ(S_H−S_L) − 16Δ(B_h−B_l).

Both floors are at least one below h,l respectively, so S_H−S_L≥2Δ. Also B_h≥B_l for integers h>l≥1. The cost drops strictly, by at least 12Δ² per extra cross edge. This extends across parity-admissible changes by summing unit comparisons. In particular the optimum is not generic greedy assortativity: it uses maximum disassortative mixing **and** balanced local incidence.

Exact replay: all 5,164 labeled bidegreed graphs through n=6 (51 degree inventories) matched the optimal formula and the strict cut-size comparison. With three or more degree values the neighbor sum depends on several cross-degrees, so this is not an exchange proof for arbitrary inventories.

## Archive splices

* [Ordered rainbow square-sum forest caps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-cover-rainbow-square-forests-quadratic-cap.md): reserving a named rank only works after proving that its incidences are physically realizable. Here edge relocation proves realizability for the rounded optimal incidence profile.
* [Signed Gram repair with positive continuation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-signed-gram-positive-continuation.md): both objectives are quadratic in local overlap, but this one uses convex degree balancing rather than inverse-Gram positivity.
* [Centered reserve digits and witness cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-reserve-digits-nonperiodic-cost-spikes.md): existence under one allowed register can hide a large cost. Here two states with the same overall quota can have different fourth-walk corrections until the vertex loads are balanced.
* Read [Plasma word_values L811–875](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L811-L875): the conditioned parity-walk shape changes after passage even when its common leading law is the same. That comparison is probabilistic, not an identification with the degree-sequence exchange.
