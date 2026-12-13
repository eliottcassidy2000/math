# All fixed edit budgets: a closed rate for the binary three-bit seam

Let D_k(q) be the minimum size of a fixed direct-edge bank detecting every nonempty pattern of at most k distinct-row transverse edits from a known baseline. Assume equal populations in the eight phases of F₂³. For every fixed k≥2,
$$
 D_k(q)=\lambda_k q+O_k(1),\qquad
 \lambda_{2j}=2-\frac{2}{3^{j+1}-2},\qquad
 \lambda_{2j+1}=2-\frac{1}{3^{j+1}-1}.
$$
There are infinitely many balanced sizes attaining the leading coefficient exactly, and for every size the indicated linear expression is a lower bound. For k=2,3,4 these are 12/7,15/8,48/25. For k=5,6,7 these are 51/26,156/79,159/80. This is for binary transverse scalar-difference probes with the baseline known, not odd-field zero flags, general cheap edits, or adaptive recovery. The same bound is a deterministic adaptive worst-case detection bound, and any fixed bank detecting 2k active rows recovers arbitrary patterns on at most k rows.

This generalizes the separately checked [five-, six- and seven-row layers](SEVEN.md) and takes as base cases the [two-edit bank](https://github.com/eliottcassidy2000/math/tree/c92d208a854d743811062631dd4b950d06a439cc/research/additive_seam_exact_transverse_probe_bank_20261213), [Cauchy's three-edit rate](https://github.com/eliottcassidy2000/math/commit/e01c0ab48c9544950fff960062bf3c16e465016a), and the [four-edit theorem](README.md), including [Fermat's independent construction](https://github.com/eliottcassidy2000/math/blob/0827ed3508277a8df601cef4238a5b669b77b66/research/fermat_four_transverse_edits_girth_probe_coefficient_20261213.md). [Euler](https://github.com/eliottcassidy2000/math/blob/aeaa96cd5b1484c71458495570e7239f8a587036/research/five_edit_scalar_probe_rate_residue_rings_20261213.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/849cbea9a96bbecb827c490cef4909274e0f817f/research/shannon_six_edit_scalar_probe_rate_residue_rings_20261213.md) independently establish the earlier five- and six-edit rates in more general dimensions and residue rings. The statement here keeps the dimension and field fixed to give a closed formula for arbitrarily many fixed edit rows.

## The reverse-arm argument at any depth

Discard constant intra-phase probes. Local span gives minimum degree three. Let L be the degree-three rows, H the degree-at-least-five rows, h=|H|, T the sum of degree minus four on H, and s the number of H-to-L edges. Degree-three rows have basis signatures; degree-four rows have a single circuit parity check, as in the earlier proofs. Work in the graph obtained by removing H. Take its breadth-first layers about L, with a fixed forest of chosen parents. Components that never meet L are left unlayered. For k≥5 shortening high stars to their low edges gives s≤2T and h≤T, as in the five-edit proof.

An arm following the chosen parent backward can always be completed when each parent edge is in the child's circuit. If its entering edge (from the already chosen part of the cancellation) is outside the circuit, stop with that singleton. Otherwise toggle it together with the parent edge and continue. At a degree-three root any subset of the basis edges is allowed. If two arms merge, merge their two entering edges at that vertex: continue through the parent precisely when the two entering edges have odd circuit parity. This cannot increase the vertex count relative to continuing both separately.

These observations give three local conclusions:

1. For an edge from layer d to layer d+1, its incidence at the farther end is in the circuit whenever d+2≤k. If it were a coloop, toggle its singleton at the farther end and close the nearer end by a backward arm (stop immediately if that incidence is itself a coloop). Induction supplies the parent-edge condition. The resulting cancellation uses at most d+2 vertices.
2. No edge within layer d is allowed if 2d+2≤k. At degree-four ends use the joining edge and finish in either direction by the backward rule (an outside incidence can stop immediately). At degree-three ends use basis singletons. Two completed arms, even before merging, use at most 2d+2 rows.
3. A row at layer d+1 has at most one neighbor in layer d when 2d+3≤k. Both incidences at the farther end are in its circuit by (1). Switch both together and finish the two arms from layer d. Their total size is at most 2d+3.

In (2) the arms stay strictly below their start layers after the first step, so do not revisit the joining edge. In (3) the arms likewise do not reach the center again. When arms merge, the described replacement is on distinct entering tree edges at their first common ancestor, and all subsequent edges toward the root are used at most once. This supplies actual nonzero star signatures whose entire set of changes cancels, not just paths of eligible vertices.

## Exact lower coefficient by layer accounting

Let L_i be the size of layer i (L_0=l), and e_i its number of edges to H, so e₀=s. Write S_j=(3^{j+1}−1)/2 and set S_{−1}=0. Edges in the low-degree graph join equal or successive layers.

* **Odd k=2j+1≥5.** Up through layer j there is a unique parent, and layers through j−1 have no internal edge. Thus L_(i+1)=3L_i−e_i for 0≤i<j. Summing the layers gives S_j l as the unsubtracted count, with e_i costing S_(j−1−i) each. For i≥1 their total number is at most 4h+T−s. Therefore
$$
 q\ge S_j l-(S_{j-1}-S_{j-2})s-S_{j-2}(4h+T)+h
   \ge S_j l-(S_j-3)T .
$$
The last step uses s≤2T,h≤T and the geometric sum. Since the total probe count equals (4q−l+T)/2, it is at least (2−1/(2S_j))q+3T/(2S_j).

* **Even k=2j≥6.** The unique-parent layers run through j−1; the last of those has no internal edge, so it sends 3L_(j−1)−e_(j−1) incidences forward. A layer-j row absorbs at most four of these. Sum the earlier layers plus at least one quarter of those incidences. The unsubtracted count is Wl with W=S_(j−1)+3^j/4=(3^{j+1}−2)/4. The penalty for each e_i is w_i=S_(j−2−i)+3^{j−1−i}/4 for 0≤i<j, interpreting S_{−1}=0. They decrease with i, so
$$
 q\ge Wl-(w_0-w_1)s-w_1(4h+T)+h
   \ge Wl-(W-3)T .
$$
Indeed w₀−w₁=3^{j−1}/2. Therefore there are at least (2−1/(2W))q+3T/(2W) probes.

## Attaining packets, including every large-size leading rate

Take the four quotient directions {1,2,4,7} as a circuit, and use one row type per vertex of the template described next. Expand each type into the eight phases; a color-d type edge gives the matching x↦x+d. Low roots use three directions, all other types use the full circuit.

* **Odd k=2j+1.** Take one rooted ternary tree of depth j. A child's parent color is one of the four colors, and it uses the other three on its child edges. At each top type add internal phase matchings for the other three colors. The phase-expanded template is simple and bipartite by phase parity. It has 8S_j vertices and eight low roots. Distinct low roots are at distance at least 2j+1: the lifted tree edges alone leave exactly one low root per tree, and a top-to-top internal edge is needed to move between trees.
* **Even k=2j.** Take four rooted ternary trees of depth j−1. Omit a different color at each root, making top parent colors balanced, 3^{j−1} per color. Introduce 3^j common terminal types. For each color, match the 3^j top types whose parent has a different color to the terminal types. The four matchings can be chosen without repeated pairs for j≥2: at each step at most three pairs are forbidden at each endpoint on a balanced side of size at least nine, which gives a perfect matching by Hall's inequality. Thus every terminal has four colors and every top has three terminal edges in addition to its parent. The template has 8(4S_(j−1)+3^j) vertices and 32 low roots. Distinct low roots are at distance at least 2j.

In either case take a finite girth lift of the phase-expanded template while preserving all directions and the low-distance assertion. For a self-contained existence proof, give its finitely many undirected edges distinct free generators, read inverses in the reverse direction, and choose a finite permutation group in which no nonempty reduced word of length ≤k evaluates to the identity. Such a group is elementary: for each one of the finitely many reduced words, let the generator actions move along the successive distinct sites of an open path labeled by that word. They give consistent partial bijections because the word is reduced, so extend each to a permutation on that finite set. The word moves the first site to the last. Take the product of these finite permutation groups to separate all the words at once. Use the group's regular action as the matching sheets over each base edge. A simple short cycle would project to a reduced closed walk and would have to evaluate to identity, a contradiction. For even k=2 the exact bank is already available; this construction only needs even j≥2.

Now a hidden pattern on at most k vertices induces a nonempty cancellation forest. Its leaves are low rows, because all other stars have even signature. The lower bound on distance between low rows makes any such tree require at least k+1 vertices. Hence the packet works, and its proportion of low rows (1/S_j or 1/W) gives the exact coefficient. Repeat the balanced packet and use a bounded-size remainder with all pairs read as needed; leave at least k+1 rows in each phase on the remainder to guarantee an unedited witness for a nonzero form. This proves the uniform O_k(1) additive upper bound. It does not claim the exact rounded budget for every balanced size.

The linked concrete cyclic replays give small packets at k=4,5,6,7. The general finite-group lift is an analytic existence proof; no search through weights or through high-rank boards is assumed.
