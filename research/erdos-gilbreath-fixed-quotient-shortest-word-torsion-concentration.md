# Torsion-shore concentration for every fixed finite abelian 2-group quotient

2026-12-22. Refines the [all-rank lower bound](https://github.com/eliottcassidy2000/math/blob/1fb7fe8b2b0c8107e0e78e5220706058239597fb/research/littlewood-shortest-extinction-coset-tree-rarity-all-ranks.md) and extends our [exponent-four asymptotic](https://github.com/eliottcassidy2000/math/blob/0998de03289a860f40370c2c742fcecb3998dd98/research/erdos-gilbreath-exponent-four-shortest-word-shore-concentration.md) to unbounded fixed exponent.

**Theorem.** Let G be a finite abelian 2-group, K=G[2], |K|=h, Q=G/K, |Q|=q. For each fixed q, as h grows, the shortest single-forbidden extinction count C satisfies

    C(G) = C(Q) (h!)^q/h * (1+O_q(1/h)).

Here C({0})=1. In particular, for any fixed finite abelian 2-group A and G=A x C2^m, asymptotically almost all shortest words are arbitrary full-fiber permutations along a legal shortest quotient listing. The relative error is uniform in the group type at fixed q. This includes exponent eight and beyond, where a doubled switch may move whole shores instead of acting within them.

## Proof

Use the [exact Hamilton-prefix criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md): a listing starting at zero is legal iff each doubled step preserves the preceding visited subset. Work unanchored, then divide by hq. A listing with each shore contiguous is legal iff the quotient listing is legal (a union of full shores is stable under a shift iff its quotient is stable). Every permutation within a shore is free. Thus exactly q C(Q) (h!)^q unanchored listings have no split shores.

Fix a schedule of shore labels with positive run sizes. Suppose its active shore has v unvisited vertices at the beginning of a run, and w=v-u left after u vertices have been visited. At departure the nonzero doubled hop t is determined by the source and target shores. If w>0, there are two cases:

1. If t is in K, the new remaining set must be a union of t-pairs. It must have even size w and at most binom(floor(v/2),w/2) choices; this is at most sqrt(binom(v,w)), by choosing equally sized subsets of two disjoint floor(v/2)-element sets.
2. If t is outside K, the remaining set must equal the translate of the current remaining set of a DIFFERENT shore. That other set is already fixed by chronological partial choices. There is at most one choice, again at most sqrt(binom(v,w)).

The unrestricted number of choices is binom(v,w). Inside a run order is arbitrary. Thus sequential conditioning (including other checks can only decrease the count) bounds the fraction of legal permutations across the named shore schedules by

    prod_shores sqrt(prod_runs u! / h!).

This telescopes, including the last full departure of a shore where w=0 and the ratio is one. The argument needs no independence after conditioning.

There are at most q! [q(q+1)]^L schedules of shore labels with L extra runs over the q required ones, by recording order of first appearances and positions and labels of extras. Let c=q(q+1), W_u=sqrt(u!), and define

    B_h = sum_{r>=1} c^(r-1) sum_{u_1+...+u_r=h} prod_j W_(u_j)/W_h.

The sum is over positive ordered compositions. Then

    B_h = 1 + c sum_{u=1}^{h-1} binom(h,u)^(-1/2) B_(h-u).

The reciprocal-square-root binomial sum is O(h^(-1/2)); the sum with u=2,...,h-2 is O(h^(-1)) (the endpoints 2,3 individually and the remaining at most h terms each O(h^-2)). A finite-threshold induction gives bounded B_h: for h beyond a threshold the coefficient sum is below 1/2; choose a finite initial bound at least 2. The recurrence yields B_h=1+O_q(h^-1/2). Further,

    B_h - 1 - c sum_{u=1}^{h-1} binom(h,u)^(-1/2)
      = c sum_{u=1}^{h-1} binom(h,u)^(-1/2)(B_(h-u)-1)
      = O_q(h^-1).

Indeed the u=1 term is O_q(h^-1), the u=h-1 term is zero, and all the interior terms sum to O_q(h^-1). Expanding B_h^q therefore bounds *all* schedules having at least two extra runs by q! (h!)^q O_q(1/h).

For exactly one extra run, the only split shore is the first and only partial shore. Every other shore is empty or full at its first departure. A doubled hop outside K would move that partial shore to a different shore with the same partial cardinality, impossible. Its first departure therefore has t inside K, so both parts of that shore must have positive even size (h is even for nontrivial G). In the sum for exactly one extra run, u=1 and h-1 are impossible; the interior sum is O(1/h). This bounds the one-extra-run contribution at the same order.

Combine and divide by hq. Since C(Q)>=1 (e.g. recursive coset-tree listing), comparing with the unsplit count gives the claimed relative O_q(1/h). QED.

The proof is an unrestricted schedule bound, not just a count of the one-return stratum. It shows why the exponent-four analysis was stronger in its correction coefficient: in higher exponent, two partially used shores can be translated onto each other, and the multi-return stratum itself can contribute at order 1/h.

## Three archived mechanisms

* [S279 marked-moment compiler for A000568](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/session279_interval_tightening_20261112/enumeration/PROOF.md) treats all interactions meeting selected cycle lengths exactly, rather than truncating the objects themselves. Here the unsplit quotient is exact and every extra-run pattern is controlled as a weighted remainder.
* [Erdős 600 block peeling in permutation covers](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/littlewood_erdos600_permutation_block_peeling_20261212.md) retains full invertible permutation blocks instead of scalar labels. Case 2 above uses precisely a named permutation between two shores, fixing the entire remaining set rather than just its size; this is a shared mechanism, not an implication for #600.
* [Tagged automorphism tower exact transporter](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/research/automorphism-tower-tagged-carry-exact-transporter.md) separates coordinates individually preserved from those carried by a symmetry. Here the doubled hop acts internally on the shore or transports it, with distinct conditional counting bounds.

The abstract group carrier remains separate from variable-distance raw gap lifts and from consecutive prime adjacency. No proof of Gilbreath follows.
