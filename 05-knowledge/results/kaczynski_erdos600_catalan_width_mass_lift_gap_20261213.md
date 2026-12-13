# A Catalan width lift can lose an arbitrarily large factor

Continue the [one-signed-class residue optimum](https://github.com/eliottcassidy2000/abstract-structures/commit/44c6d1280514071d8b929efc912b9fe034d48813), the [skew double-cover residue approximation](https://github.com/eliottcassidy2000/math/commit/e6601025537745f20354b9b28350e4bb2c6f59e2), and the [shared-shore width rounding theorem](https://github.com/eliottcassidy2000/math/commit/6ae69187f100306eaa48165910e8ffbe1e4e630d). Even if every box individually realizes every residue and every allowed chart lies arbitrarily deep in the central chamber, the exact **total width** can prevent a residue-optimal repair from lifting. The gap in the number of loose edges is unbounded. This is a statement in the marked Catalan chart model, not a construction for unrestricted Erdős #600.

Use C=Catalan(k) and odd prime q=2k+1. Normalize all widths by C, so the normalized integer widths y_v have a prescribed integer total T. Assume all allowed edge widths lie deep enough in the central chamber for the [central lattice criterion](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) to apply. An edge is tight exactly when y_u+y_v≡0 mod q. In a width problem the residue of y_v alone is not its cost in the total T.

## 1. The exact box-and-mass lift

For proposed residue x_v∈{0,…,q−1} and an integer normalized box [l_v,u_v], let
```
a_v = l_v + ((x_v−l_v) mod q),
b_v = u_v − ((u_v−x_v) mod q).
```
It lifts if and only if all a_v≤b_v, T≡Σx_v mod q, and Σa_v≤T≤Σb_v. Necessity is immediate. For sufficiency start at all a_v and distribute exactly (T−Σa_v)/q integer units, at most (b_v−a_v)/q per vertex; these independent integer intervals have no holes in their sum. If, within a fixed residue class assignment, the chart's relaxed linear objective is Σdeg(v)y_v, maximizing it means filling those q-units in descending degree order. This assertion concerns the linear part only; it does not identify a loose-edge count with numerical rounding loss.

In particular, if every box has length at least q−1 and the target mass lies at distance at least n(q−1) from both aggregate box boundaries, **every** residue solution of the required total lifts. This gives one precise regime in which a residue optimizer or the double-cover approximation really does supply widths (still in the marked chart model). In common boxes [B,B+q−1+qJ], B≡0 mod q, a proposed signed pair on A,B' with amplitude r has minimum excess mass r|A|+(q−r)|B'|; its maximum is larger by qnJ. This lower signed mass can be much larger than its residue.

## 2. A deep-chamber lift gap as large as minimum degree

Give every vertex the same normalized box [B,B+q], with B a sufficiently large multiple of q. These boxes contain every residue and both lattice endpoints, and for arbitrarily large B every allowed adjacent ratio is uniformly close to 1, strictly inside the central chamber. In the tight lattice the two orientation multiplicities are, for example, ((k+1)y_u−ky_v)/q and its swap; for large B both are then above any fixed page-cap cutoff.

Prescribe T=nB+s with 1≤s<q. For any actual widths write r_v=y_v−B. Then r_v≥0 and Σr_v=s<q. In particular every edge touching a positive r_v has 0<r_u+r_v<q, so is loose. Conversely all edges between zero excesses are tight. The minimum number of loose edges is therefore exactly **δ(G)**: every nonempty support touches at least that many edges, and putting all s on a single minimum-degree vertex attains it. The same proof with nonnegative edge weights gives the minimum weighted degree.

Now take the residue example consisting of K_(r,r+1) attached to a clique of order r+2 by one bridge, r≥2. In the residue-only problem, put opposite nonzero signs on the two unequal bipartite shores, scaled to have total s mod q, and zero on the clique. Only the attaching bridge fails. A zero-cost assignment is impossible on this connected nonbipartite graph over an odd field, so the residue optimum is one. Meanwhile δ(G)=r, and the actual normalized width problem above has optimum r. In particular even a factor-two residue approximation is not a factor-two algorithm for physical widths without some condition on the mass slack. Arbitrarily deep boxes with complete local residue visibility are not enough.

## 3. A mass bound more local than total residue

When the box baseline has residue zero, use nonnegative excesses r_v as above, now allowing total s beyond q. Every tight edge with nonzero residue at an endpoint requires r_u+r_v≥q. A matching of j such edges therefore costs at least jq from the actual mass, even if the total residue is very small. The graph of these nonzero tight edges is bipartite on each component (opposite nonzero residues alternate at odd q). Thus it has a vertex cover of size at most floor(s/q) by the matching–cover theorem. This gives a sparse marked budget on where true nonzero tightness can live in low-excess boxes, something no purely modular charge comparison can certify. With s<q the matching bound already forbids every such edge, matching the sharp minimum-degree example.

The open transfer is from these exact width feasibility and mass tests to the actual extremal chart allocation for Erdős #600, and ultimately to unrestricted graphs. In particular this note controls neither which charts a large extremal graph supplies nor how to trade their numerical defect costs under shared constraints.

## Three archive transfers

- [Petersen double-cover winner-deck metric](https://github.com/eliottcassidy2000/math/commit/61b10b42b8a9e4112e53084ad50a0dd850e1036b): projecting to a deck can forget the named resources needed to attain a compatible lift. The residue chart here forgets the integer mass consumed by opposite labels.
- [Prime hexagon and integral duality square](https://github.com/eliottcassidy2000/math/commit/3cb44ee6399d4117de5c7de9af03a7d79e503912): commutative comparisons do not by themselves control an integral defect. Here every modular box has full support but the marked total still blocks the least-cost pattern.
- [Two-slope marked CRT overlap](https://github.com/eliottcassidy2000/math/commit/913b35384f1ba0778e30edd9ee81c1ceb7d9920a): preserving a scalar report can lose a simultaneous constraint. The joint overlap in the present width problem is an exact sum of interval representatives, not a collection of separate residue reports.
