# Heterogeneous leaf prices: rooted distance DP and spanning-tree phase diagram

2026-12-23. Extends [zero-component discount](https://github.com/eliottcassidy2000/math/commit/7aa6df7f4ad26513f301608b10ff73f2b1e7dee2) and [Euler's weighted seam tariff](https://app.slack.com/archives/C0CR5PHT4LR/p1798040131552139).

## Exact reduction, including dominant prices

Retain the preceding leaf-only geometry: a minimal marked skeleton H, at least four eligible target arms per marked root u (three with nonantipodal lengths also suffice), nonzero leaf lengths mod Q=M/gcd(M,2), common free offset mod M, D=2e+f+1 independent-read separation demand. Each leaf i at u has positive per-read price c_ui; interior pendant probes are disallowed, or no cheaper than that leaf. Arbitrary positive skeleton-site prices are allowed. Suppress unmarked degree-two vertices of H, form the zero-edge forest modulo Q, and define w_e to be the cheapest interior probe with nonzero relative phase on zero edge e (infinite if unavailable).

Write W_u=sum_i c_ui and a_u=max_i c_ui. For each root choose integer m_u in [0,D]. Define the local tariff

   P_u(m) = a_u m + (W_u-a_u) max(m,D-m).

On each zero edge choose integer x_e>=0 at price w_e x_e. The exact global minimum is

   minimize sum_u P_u(m_u) + sum_e w_e x_e
   subject to m_u+m_v+sum_{e in path(u,v)} x_e >= D
   for every pair of distinct marked roots in the same zero component.

No constraint between different zero components is needed. This is an ordinary fixed terminal-distance problem on trees; attach one virtual terminal to each root by an edge of length m_u and price P_u(m_u).

Proof: within one root, all arm-count pairs must sum to >=D. For a given minimum m, each other arm must have at least max(m,D-m) votes. Concentrating the lowest count on the most expensive arm is cheapest, and the displayed local price is attained with those counts. For a cross-root pair in the same zero component, select their minimum-count arms. All probes on other arms project to the shared phase; only the two chosen arms and useful probes on their zero-edge path can distinguish the common shift. This forces the constraint. Useful skeleton reads can be priced at their cheapest nonzero relative phase. Counts above D may be capped: for every pair and every offset shift, its distinguishing count remains >=D whenever any capped site contributes, and otherwise does not change.

Conversely choose the canonical leaf bank for the local m's and x_e copies of each cheapest useful skeleton probe. Any same-root pair satisfies the pair inequalities, hence all projection classes have at least D votes outside, as in the preceding theorem. At distinct roots, sibling arms carry >=D votes at both roots. If they are in different zero components, those votes or a third root supply two differing phase classes with >=D votes each. If they are in one component, the designated minimum-count arm inequality guarantees >=D votes outside the common root phase, also for every other choice of the two leaves. All noncommon phases already have >=D sibling votes outside. Thus the constraints suffice.

## Linear-in-demand exact compiler

Root each component. The DP A[s], 0<=s<=D, is the least price of a descendant bank where all descendant-terminal distances are >=D, and the distance from the current vertex to its nearest terminal, capped at D, is s. Empty subtrees have state D at price zero. A marked root contributes a virtual child with array P_u(s).

Across a skeleton edge with price w, the child array becomes

   B[b]=min_{a<=b} (A[a]+w(b-a)).

This also holds for capped b=D; with w infinite only b=a is allowed. Evaluate in one scan by a prefix minimum of A[a]-w a.

To combine arrays A,B, define suffix minima A^+(j)=min_{a>=j} A[a], similarly B^+. The new minimum distance is s and the two old nearest terminals must sum to >=D. Thus

   C[s]=min(A[s]+B^+(max(s,D-s)), B[s]+A^+(max(s,D-s))).

This is another single scan. Indeed the minimum of the two old nearest distances must equal s; all cross-pair distances are at least the sum of these minima and the minima are attained. The optimum is min_s A[s] at the component root. Complexity O((|V|+|E|)D) arithmetic operations, memory O(D|V|) for backtracking, without enumerating leaf subsets or all terminal pairs. It is pseudopolynomial in binary-encoded D, not a general complexity collapse.

## Balanced prices: the hidden maximum spanning tree

Suppose every root has a_u<=W_u-a_u (no arm costs more than all others together). Then for even D the optimum is (D/2) sum_u W_u. For odd D put b=(D+1)/2. Each root can be replaced by b on every arm, or b-1 on its most expensive arm and b on all others. Any actual root bank costing below b W_u has m<=b-1, and its saving is at most a_u: explicitly b W_u-P_u(m)=a_u+(b-1-m)(2a_u-W_u)<=a_u.

Two discounted roots must be separated by some useful skeleton probe. Thus, for a cut set F, save at most the maximum a_u in each surviving marked component and pay at least sum_{e in F} w_e. Equality follows by putting one low arm at a root attaining that maximum and buying one probe per cut. Unmarked components can be reattached by removing a cut, improving price, so we need only forests in which every component has a mark.

This is exactly a maximum spanning tree. Augment each marked zero component with a hub h and an edge h--u of weight a_u for each marked root. Give the physical edges weights w_e (uncuttable ones are contracted first). A spanning tree contains exactly one hub edge per component of its retained physical forest. Conversely every such forest and one chosen marker per component gives a spanning tree. Its weight is sum of retained w_e + sum of chosen a_u. Consequently the exact price is

   b sum W_u + sum_e w_e - sum_components MaxST(augmented component),

where sums use finite, uncontracted edges (parallel hub edges are permitted after contractions; vertices with no mark are allowed). Kruskal gives O(E log E) independent of D. With uniform a_u=c this is Euler's weighted component cut law; the cut families are precisely independent sets of the cographic restriction obtained by identifying the marked vertices. If F creates U unmarked components, its cographic rank is |F|-U=C(F)-1 per original marked component. Thus the odd vote coupons are literally a matroid rank, not just a resemblance.

## What changes under dominance
With one uncuttable zero edge, D=3, roots priced (100,1,1,1) and (1,1,1,1), the true solution uses minimum counts 0 and 3. The first root pays 9 and the second 12, total 21. Insisting on b or b-1 everywhere cannot do better than 114. A single expensive leaf causes a full Ferrers-like exchange of one root's low register against the other root's high register. The nearest-terminal DP handles this regime and the balanced phase without switching mathematical models.

## Integer replays
30 two-root cases with actual mod M=3 or 4 distance words, D=1,2,3, nonaliasing interior zero-edge seam and independently varied integer leaf/seam prices including dominant arms: compared exact DP with exhaustive bounded integer read multisets, checked 1,207,313 complete banks. Additional 1,500 random balanced-price weighted zero forests (2--15 vertices, D=1--12) compared the DP with augmented maximum spanning tree; all matched. Enumeration is finite because each count can be capped at D. The theorem is general, not inferred from these checks.

## Historical mechanism links
- [Tight junction skeleton and seam prices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md): local independent prices become an actual coupled optimization on the junction graph.
- [Noisy parity column defect syndrome](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/noisy-parity-column-defect-syndrome.md): after retaining the joint syndrome, a residual graph optimization replaces the exponential bank.
- [Dyadic slack path packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/dyadic-slack-path-packing.md): a shortfall propagates only across the live register. Here the minimum terminal distance carries precisely the cross-child feasibility test; parity matters in the balanced regime.
- [Mac Lane coherence versus comparison cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): the gluing operation is coherent but choosing local cheapest savings independently can overrun the common phase. The saving matroid supplies the missing global price.
