# Joint move squares: a composable certificate and a new exact \(+2\) rail

**Status (2026-12-01):** definition, composition laws, an unbounded family of exact two-apart path counts on the same label sets, and a route obstruction inside their specified three arcs. No all-target or single-arc claim for that rail.

## 1. The object is a marked square, not a pair of numbers

A **joint move square** is a tournament \(T\) on fixed labels, together with disjoint sets \(E,F\) of arcs to reverse and a certificate of all four values
\[
 (h_{00},h_{10},h_{01},h_{11}).
\]
The moves can be single arcs or marked compounds. Disjointness concerns arcs, not necessarily their endpoints. Record
\[
 h=h_{00},\qquad u=h_{10}-h,\quad v=h_{01}-h,\quad w=h_{11}-h_{10}-h_{01}+h.
\]
Thus the readout on the Boolean labels \(e,f\) is \(h+ue+vf+wef\). The reversals commute as board operations; the **effects** commute additively exactly if \(w=0\). A square can be used as an exact \(+d\) macro from one specified corner to another, with interior corners retained as the guard. For example, the [earlier 153 and 371 squares](../armstrong_farey_divisor_chart_20261201/README.md) both had individually useful shifts but nonzero mixed terms. The [common-sink response](../recaman_joint_ternary_followup_20261201/README.md) structurally forces strictly negative pair interactions.

The same count at two corners does not identify the marked board; the labels and the available next moves remain part of the object. A bound on each individual move says nothing by itself about the doubly changed corner or the legality of a bounded intermediate route.

### Composition rules

* **Ordered join:** for two boards, their path counts multiply. Thus synchronized squares on disjoint labeled vertex sets compose by multiplying corresponding corners. For independent choices of one side in each factor, endpoints \(a,b\) and \(c,d\) produce \((ac,bc,ad,bd)\). The mixed response is \((b-a)(d-c)\) even though the edits lie in disjoint factors. The comparison between the two singly changed corners is the determinant \(bc-ad\). For example \(a=c=h,\ b=h+2,\ d=h-2\) cancels first-order shifts at the double corner and gives \(h^2-4\), not \(h^2\).
* **Homogeneous inflation at a marked vertex:** retain the numbers \(c_j\) of spanning skeleton words with \(j\) visits to that vertex, all other labels visited once. Replacing the vertex by a \(k\)-chain weights \(c_j\) by the number of ordered decompositions into \(j\) nonempty runs, namely the number of surjections from the \(k\) labels to \(j\) numbered slots. The chain determines the unique increasing sequence inside each slot. Hence square signatures lift componentwise with these same coefficients. If the marked vertex has just one out-neighbor, there are at most two visits, so
\[
 H_k=H_1+(2^k-2)(H_2-H_1)/2.
\]
This is because any return excursion consumes the sole out-neighbor, which is not available to a second excursion. The cases \(k=1,2\) therefore certify an all-width formula, not just two data points. The moves used below do not touch the inflated vertex.

## 2. A four-corner guard that turns two large moves into \(+4\)

Use the outgoing-mask board
\[
 (254,252,120,112,224,192,128,12)
\]
with marked vertex 6, whose sole out-neighbor is 7, and mark the two single-arc reversals on \(\{0,2\}\), \(\{2,7\}\). Replacing vertex 6 by an ordered \(k\)-chain, and writing \(X=2^k\), the exact four corners are

| Right moves | \(k=1\) | \(k=2\) | All \(k\ge1\) |
|---|---:|---:|---:|
| Neither | 23 | 47 | \(12X-1\) |
| First only | 71 | 143 | \(36X-1\) |
| Second only | 9 | 17 | \(4X+1\) |
| Both | 27 | 51 | \(12X+3\) |

All four backgrounds leave the sole out-neighbor invariant. The mixed term is \(-16X+2\). The two singleton shifts are \(24X\) and \(-8X+2\); using both gives the fixed absolute shift \(+4\). This serves as a two-arc macro with exact signed behavior and an explicit obstruction to doing it near its endpoint interval. The top state is the ordered join of a directed triangle and the appropriate nearly transitive board.

## 3. Use that compound as one side of a second square

On the left use the [same-arc \(6\cdot2^k\pm1\) rail](../chanpak_63_group_actions_20261129/PAIRS.md): board \((14,12,24,16,3)\), reversal on \(\{0,2\}\), vertex 3 inflated to width \(k\). Its counts are \(h,h+2\) with \(h=6X-1\). Make an ordered join with the right board. Use **one** left arc as the first move and **both** right arcs as the second, since their joint square in §2 has certified that compound. The two singly changed corners now have counts
\[
 (h+2)(2h+1)=2h^2+5h+2,\qquad h(2h+5)=2h^2+5h .
\]
Their difference is exactly two, by a determinant identity; no density or prime assumption enters. The outer mixed term is \(2\cdot4=8\). The midpoint \(2h^2+5h+1=72\cdot4^k+6\cdot2^k-2\) is \(1\bmod3\) for every \(k\ge1\). First pairs are \((297,299),(1173,1175),(4653,4655)\). From either endpoint to the other requires three marked arc reversals (one left, two right), on an explicit board of \(2k+11\) vertices. No assertion is made about minimum edit distance up to relabeling or about another host's single arc.

This nested use certifies an exact smaller gap than any selected large shift. It also certifies why the three constituent edits cannot be ordered into a monotone path on this particular cube: between the opposite right corners, one of the two singleton-right states must be visited. For either left state the right second-only count is at most \((6X+1)(4X+1)\), less than the low endpoint. For either left state the right first-only count is at least \((6X-1)(36X-1)\), greater than the high endpoint. These inequalities hold already for \(X\ge2\). The barrier still holds if marked edits are repeated; this does not exclude unmarked edits. This complements the [older commuting prime square](../chanpak_commuting_six_20261117/README.md), where tracking the intermediate states also mattered.

## 4. Collatz analogy with an exact guard

For the shortcut map \(T(n)=n/2\) if even and \(T(n)=(3n+1)/2\) if odd, the two-letter words \(00,01,10,11\) are legal on classes \(0,2,1,3\bmod4\), respectively. Evaluating at their corresponding \(4t+r\) gives \(t,3t+2,3t+1,9t+8\). The middle two have identical slope and a unit difference. They are **not** branches one can freely apply to the same input. Their outputs have opposite parity, so literally even the next common parity branch is blocked. More generally, a common legal suffix of length \(j\) exists for both prescribed outputs exactly when they are congruent modulo \(2^j\); along it their difference changes by the factor \(3^\nu/2^j\), where \(\nu\) is the number of odd steps. At each step, agreement of parity makes division by two on the difference legal, and the odd multiplier 3 preserves the remaining divisibility test. This is the finite parity coding associated with [Terras–Everett, as surveyed by Lagarias](https://cecm-wayback.dcr.sfu.ca/organics/papers/lagarias/index.html).

The tournament analogue is to carry **the guard and the exact response**, not just the fact that two outputs are adjacent. In §3 the same dyadic width is the compatibility certificate, the factor determinant forces absolute rather than modular adjacency, and the right face certifies the cost of opening that guard. An all-target construction would need a way to attach such a square at a prescribed height or combine it with a genuine height-reducing inverse. Neither follows from the sparse midpoint sequence.

Run `node move_square.js` for the reusable square interface, all four right-hand counts through width six, and all eight literal joined boards through width three.
