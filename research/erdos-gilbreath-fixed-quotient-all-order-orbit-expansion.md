# All fixed orders of the shortest extinction expansion, arbitrary exponent

2026-12-22. Combine the [even-shore theorem and first correction](https://github.com/eliottcassidy2000/math/blob/077b68192e745a371c44b881534400b8dfc2599b/research/erdos-gilbreath-all-two-groups-even-shores-first-correction.md) with [Hardy's exponent-four finite orbit recipe](https://github.com/eliottcassidy2000/math/blob/64d98bdd74c6fdd261505c7943648fbb4d25b465/research/hardy-exponent-four-shortest-extinction-second-shore-correction.md). The new issue is that a translation can transport short slots across shores.

**Theorem.** Fix any finite abelian 2-group Q. For G with G/G[2] isomorphic to Q and h=|G[2]| tending to infinity, the normalized count

    Z_Q(h) = C(G) h / (C(Q)(h!)^|Q|)

has an expansion to every fixed order D:

    Z_Q(h) = 1 + sum_{j=1}^D a_j(Q) h^-j + O_(Q,D)(h^(-D-1)),

with all a_j(Q) rational and computable by a finite enumeration independent of h. In particular a_1(Q)=2t(Q) as previously proved. The recipe below works at arbitrary exponent.

## 1. Rigorous truncation to short slots

Use the universal even-run law, h=2M, and pair units u for each positive run. For a fixed shore composition, the conditional counting bound normalized by h! is prod w_u/w_M with w_u=(2u)!/u!. With c=q(q+1) the bound on the number of shore-label schedules supplies a factor c per extra run (and the fixed q!). Let T_(M,k) be the c-weighted sum of such normalized composition ratios over at least k extra runs in one shore. T_(M,0) is bounded by the earlier convolution estimate. For k>=1,

    T_(M,k)=c sum_{u=1}^{M-1} [w_u w_(M-u)/w_M] T_(M-u,k-1).

For u<=M/2 the coefficient sum is O(1/M), and induction bounds T_(M-u,k-1)=O_k(M^(-(k-1))). For u>M/2 put v=M-u; T_(v,k-1)=0 unless v>=k, and the sum of reciprocal binomials from v=k through floor(M/2) is O_k(M^-k). To verify the latter, split off v=k,...,k+1 and bound the rest by M times 1/binom(M,k+2). The inequality w_u w_(M-u)/w_M<=1/binom(M,u) finishes induction. Thus T_(M,k)=O_(q,k)(M^-k). Across q shores this bounds all schedules with >D total extra runs by O(M^(-D-1)) relative to (h!)^q.

Now fix at most D extra runs. In any shore with r<=D+1 runs let b be the total number of pairs outside its largest run. The conditional bound is at most 1/binom(M,b), since w-products are at most the reciprocal multinomial (use the multinomial inequality binom(2M;2u_i)>=binom(M;u_i)^2). The count of compositions with this b is at most (D+1)(b+1)^D. Since the largest run has >=M/(D+1) pairs, b<=M-M/(D+1). The sum over b>D is O_D(M^(-D-1)): the finitely many b from D+1 through 2D+2 each obey the assertion, and the rest have both b and M-b >=2D+3 for large M, giving O(M^(-2D-3)) per ratio even at worst. Summing at most O_D(M^(D+1)) weights is more than sufficient. Other shores' bounded convolution weights keep the error at the same order.

Hence retain only schedules with at most D extra runs total and with at most D pairs outside the largest run in **each** shore. These properties yield finitely many run patterns with each long run size h-2b and all other run sizes bounded independent of h. For large h the large run is unique in each shore.

## 2. The finite orbit labels (including transport)

Identify 2G with Q using the doubled map G/G[2] -> 2G. As a group of translations on G, 2G acts freely. Its action on shore labels Q is addition by 2Q (translation t identified with x in Q acts on shore labels by +2x).

Let d=|Q[2]|. An orbit of 2G meets exactly the shores of one coset S of 2Q in Q. It meets each such shore in exactly d vertices. Consequently for each coset S there are h/d orbits of this type. For each orbit choose one arbitrary representative in a predetermined shore of S, so the vertices are indexed by coordinates x in Q using the free translation action. The shore of coordinate x is representative shore +2x. This finite coordinate description is independent of h.

Keep every small-run slot in its chronological, named position, including the slots of small runs after the big run. Enumerate:
* a partition of those slots into orbit classes, each class assigned a type S;
* a coordinate x in Q for each slot, respecting its named shore and with no repeated coordinate within a class.

Orbit classes can be ordered by first appearance of a slot. For each type S, if there are b_S classes, there are precisely (h/d)_(b_S) choices of distinct actual orbits in this order.

At every departure, a shore before its large run has a finite named visited set; a shore after that run has visited complement equal to the finite named unvisited set. For sufficiently large h the two cardinality regimes are disjoint. For a candidate doubled hop x, translation either stays in a shore or moves it to another; the required equality of visited sets is impossible between regimes, and otherwise is exactly equality of the relevant finite sets after adding x to their orbit coordinates. These equality tests use only the chosen finite orbit-class partition and coordinates. Therefore one can check ALL switch conditions in a finite enumeration without ever naming a long run's actual vertices. Inside a shore every step is free.

For every admissible orbit assignment, the remaining h-2b_i vertices in shore i can occur in arbitrary order in its single long run. Its exact contribution is

    prod_S (h/d)_(b_S) * prod_i (h-2b_i)!.

There is no anchor constraint at this stage. Dividing by hq anchors by translation, with q=|Q|. After normalizing by the unsplit count q C(Q)(h!)^q for unanchored listings, the retained sum is a finite sum of rational functions of h; factorial ratios are reciprocal finite falling factorials. Since the discarded contribution is O_(Q,D)(h^-D-1), Laurent expansion at infinity gives every coefficient through order D by exact rational arithmetic. The leading coefficient is one by the previously proved asymptotic. This is an effective all-order prescription, not an empirical fit.

## Three archived mechanisms

* [S139 prime-padding orbit count](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/session139_incidence_moduli_and_stability_20261102/all_moduli/PRIME_PADDING_ORBITS.md) uses free opposite-pair representatives and an exact phase/support test; the present free action instead keeps each short slot's coordinate, including translated shore labels.
* [Paley II PGL sign compression](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/PGL-SIGN-PATTERNS.md) counts whole patterns at their exact orbit multiplicities rather than by size; precisely this distinction matters for short slots that may share an orbit but not its coordinate.
* [July modular free-factor path-lifting synthesis](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/07-reflections/modular-free-factors-path-lifting-and-divisor-sidecars-codex-20260728.md) isolates the missing compatibility of two separately trivial restrictions. Here using only the within-shore orbit labels would miss the common transport; the full Q coordinate closes it.

No claim of a variable-distance lift or prime adjacency, nor that the constants are uniform in growing q or D.
