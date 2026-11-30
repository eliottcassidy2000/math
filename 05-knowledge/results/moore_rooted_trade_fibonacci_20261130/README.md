# The 1, 3, 21, 55 clock and the minimum trade in a rooted Moore chart

**Conditional geometry, exact bounds.** In a degree-57 Moore graph rooted at one site, freeze its radius-two *tree* (the root-to-hub and hub-to-leaf edges, not the cross contacts). Every nontrivial trade preserving that tree removes at least **112 old contacts**. This is sharp on named sites if a graph exists: transpose two leaves in one branch. The same transposition attains **114 changed sites**, and every trade attaining 114 sites in this chart is of that form. Thus a nontrivial change modulo the leaf labels requires a larger site footprint. Neither the existence of the graph nor the existence of a non-relabeling trade is asserted.

This merges the [Fibonacci–triangular branch-ring transfer](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md), the [domino tourney fibres](../seven_path_fifteen_choices_20261130/TRIANGULAR.md), and the [address-free trade bounds](../moore_address_free_contact_bounds_20261130/README.md). The 57 rooted branches are not the earlier 50 equitable addresses. The branch chart exists for any root in any Moore graph; it uses no automorphism hypothesis.

## 1. Which real contacts have to move?

Each of the 57 hubs has 56 leaves. Every leaf has its hub edge and exactly one contact to each of the 56 other leaf sets. Indeed, to reach the other hub it must have one such neighbor; two would make a square. Hence all editable interfaces are perfect matchings. A changed interface replaces at least two edges, and each changed branch contains at least two changed sites.

Let \(r\) be the number of touched branches and \(k\) the number of lost neighbors at a particular changed leaf \(v\). Every removed neighbor \(x\) of \(v\) has at most \(k\) old neighbors outside the touched sites: the frozen exterior equation forces any such neighbor to meet at least one added contact of \(v\), and each added contact can pay for at most one common neighbor with \(x\). One outside neighbor is \(x\)'s hub. So \(x\) has at least \(57-k\) changed neighbors, each in a different branch other than its own. In particular,
\[
 58-r\le k\le r-1.
\]
This holds at **every** changed leaf. It forces \(r\ge30\). One single-contact leaf forces **all 57 branches** to open. These statements concern contacts, not just how many sites happen to have the same arc-count label.

## 2. Sharp 112-edge threshold and the 114-site equality case

Write \(m=\max k\) among the changed leaves. The earlier address-free note gives \(|S|\ge\max(1+m(58-m),\,1+2m,\,1+(57-m)^2)\) and at least \(\lceil(|S|+m-1)/2\rceil\) lost edges. For \(m\le54\) these alone give at least 135 removed edges, by the integer replay. For \(m=56\), 56 interfaces at the branch of one leaf are edited, each costing at least two removed edges. This gives 112.

The only remaining case is **55**. If at most 111 edges are removed, 55 altered interfaces already consume 110 edges, so no other interface may change. All edits are then incident to a single branch and meet only 55 other branches. Every changed leaf on the other side changes only one neighbor, contradicting the all-57-branches result. Thus 112 holds here as well. In fact at \(m=55\) the general upper bound of 56 on a leaf's number of editable contacts is not the decisive fact; the bottleneck is opening a missing branch without allowing a single-contact leaf to see a frozen branch.

Swapping two named leaves in one branch and fixing every other label changes two contacts in each of the 56 incident strips. The two leaves and the 112 distinct partners are precisely the changed sites. Conversely if just 114 sites change, the bounds in the previous note force \(m=56\) here: \(m=57\) is impossible due to the fixed hub edge, and \(m\le55\) would need at least 166 sites. The leaf with 56 changes touches all 57 branches, and with budget 114 there are exactly two changed leaves in each. Thus every matching at its branch changes just by swapping those two labels. Apply that transposition to the new graph; it now agrees with the old graph on the entire branch, and the residual trade has support at most 112. The address-free bound of 114 rules out any residual trade. This proves the stated classification.

## 3. Two distinct readings of the Fibonacci–triangular list

[Luo Ming](https://www.fq.math.ca/Scanned/27-2/ming.pdf) proves that the positive triangular Fibonacci numbers are \(1,3,21,55\). In the branch transfer there are exactly \(1+m(m-3)/2\) schedules when the rules allow either no hub detours or two nonadjacent detours in a ring of \(m\) branches. The four counts occur for \(m=3,4,8,12\). In the tournament board these are the same orders where the number of free arcs is \(\binom{m-1}2=1+m(m-3)/2\). Yet the actual Fibonacci family of tournaments has those numbers at orders \(1\) or \(2\), \(4,8,10\) and its Hamilton counts are powers of three. Thus equality at orders 4 and 8 compares numbers of states, not Hamilton paths.

The next filter uses actual contacts. On 56 sheets a ring has holonomy \(P\) with fixed-point trace \(f\). A specified schedule of two nonadjacent detours has \(55^2+f-1\) physical lifts, while the empty schedule has \(f\). For two versions of the rooted chart, if the old and new matchings on its ring differ in \(e_i\) rows at interface \(i\), then
\[
 |f'-f|\le \min(56,\sum_i e_i).
\]
For every start sheet with different outcome, mark the first altered matching row encountered on the old walk. At each interface the old prefix is bijective, so at most \(e_i\) sheets can be charged there. The same \(\Delta f\) changes the physical tally for every allowed even-detour schedule and its negative changes every odd-detour schedule. For a 21-ring this moves the extremes \(N_{21},N_{63}\) in opposite directions by exactly the same amount, not just modulo anything. These are comparisons within the same specified ring, not all 63-cycles in the graph.

The four numbers can also be used as caps on the number of contacts replaced at any single leaf. The results make this interpretation testable:

| cap | necessary touched branches | necessary sites | necessary removed edges |
|---:|---:|---:|---:|
| 1 | no nontrivial trade by address-free matching rigidity, using Ishida | — | — |
| 3 | 55 | 2917 | 1460 |
| 21 | 37 | 1297 | 659 |
| 55 | 30 | 166 | 112 |

The entries use the support bounds plus the branch inequality and need not be attained. Finally **55 is an allowed edit cap and a schedule count, but never a 56-sheet fixed-point trace**: a permutation cannot move exactly one sheet. This is a geometric constraint absent from a generic pairing of sockets. At this size \(21\) is a feasible trace of an abstract permutation, not a claimed trace of a full Moore ring and not a tournament Hamilton-path count. These distinctions say which parts of the four-number coincidence survive moving real contacts.

Run node verify.js to replay the numerical screens, permutation examples and the 114-site/112-edge footprint in the strip grammar. The last test only checks contacts, not Moore existence: the proof of sharpness uses a relabeling of a hypothetical valid full chart.
