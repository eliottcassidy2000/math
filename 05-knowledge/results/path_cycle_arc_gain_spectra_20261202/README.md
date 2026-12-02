# Every one-arc gain, with a fixed-cycle path construction

Write \(H(T)\) for Hamiltonian paths and \(C(T)\) for Hamiltonian cycles counted up to cyclic rotation. For a marked reversal, take each signed difference as new minus old.

* The exact spectrum of \(\Delta H\) is \(2\mathbb Z\). This was already proved with strong endpoints in [Session 199](../../../session199/physical-interpolation/PROOF.md). Here there is a one-apex construction of every even gain in which **both tournaments have exactly one Hamiltonian cycle**, so the joint response is \((2j,0)\) for every integer \(j\).
* The exact spectrum of \(\Delta C\) is \(\mathbb Z\), **not** \(2\mathbb Z\), even when both tournaments are strong. The [earlier binary comb](../../../session212/cycle-bridge/PROOF.md) proves the full absolute cycle spectrum and a unit-change flip at prescribed baselines; the proof below makes a *single* flip perform a prescribed arbitrarily large gain, with no existing cycle destroyed.

## Path gains with the spanning cycle held fixed

Take a transitive spine \(v_0,\ldots,v_{j+1}\) and an apex \(a\), with \(a\to v_0\) and \(v_{j+1}\to a\) throughout. Initially \(a\to v_j\); reverse just that arc. Every directed cycle uses the apex, so no two cycles are disjoint. The [odd-cycle packing identity](https://arxiv.org/abs/2307.05569) therefore reads \(H=1+2\) times the number of individual directed odd cycles. For a fixed pair \(i<k\) with \(a\to v_i,v_k\to a\), an odd cycle is obtained by choosing an even subset of the \(k-i-1\) intervening vertices, traveled in order. The contribution to \(H-1\) is
\[
w(k-i),\qquad w(1)=w(2)=2,\qquad w(t)=2^{t-1}\quad(t\ge3).
\]
The gain is exactly
\[
\Delta H=\sum_{0\le i<j:\ a\to v_i} w(j-i)-2 .
\]
The minus two deletes the odd triangle using \(v_j,v_{j+1},a\); the sum adds the cycles ending at \(v_j\).

Given positive even \(g\), choose \(j\ge3\) with \(W=2^{j-1}\) the largest power of two at most \(g+2\). The forced first vertex contributes \(W\). The weights for the other earlier spine vertices are \(2,2,4,\ldots,W/2\) (at \(W=4\) just \(2,2\)); their sum is \(W\) and they realize every even sum from 0 to \(W\). Hence the remaining comparisons set the gain to \(g\) exactly. The order is \(\lfloor\log_2(g+2)\rfloor+4\). In both orientations the apex followed by the entire increasing spine is a directed Hamiltonian cycle. It is unique, since starting at the apex forces the spine to be increasing. Thus both tournaments are strong and \(\Delta C=0\).

## Arbitrary cycle gains from one no-loss flip

Take a transitive spine \(v_0,\ldots,v_{m-1}\) except that \(v_{m-1}\) beats \(v_0\), and add an apex \(a\). Fix \(a\to v_0,v_{m-2},v_{m-1}\). For \(1\le i\le m-3\) select independently whether \(v_i\to a\). Reverse \(v_1\to v_{m-1}\) to \(v_{m-1}\to v_1\).

A newly created cycle corresponds to a spanning path from \(v_1\) to \(v_{m-1}\) closed by the new arc. The apex must occur before \(v_0\), because the ascending prefix starts at \(v_1\). The suffix starts at \(v_0\), and its arc to \(v_{m-1}\) is the standard one (the exception is now \(v_0\leftarrow v_{m-1}\), so that suffix must have at least one other spine vertex in between). This last requirement is automatic: \(v_{m-2}\) cannot be in the prefix, since it would then be its maximal vertex and does not beat the apex. For a fixed last prefix vertex \(v_i\) beating the apex, the choices are the subsets of \(v_2,\ldots,v_{i-1}\); for \(i=1\) the prefix is just \(v_1\). Thus the gain weights are \(1,1,2,4,\ldots\) on the selected indices. They cover \(0\) to \(2^{m-4}\) when \(m\ge4\) (at \(m=4\) just the single weight 1).

A destroyed cycle would instead yield a spanning path from \(v_{m-1}\) to \(v_1\) avoiding the flipped edge. Before the flip the only exit from \(v_{m-1}\) is \(v_0\). All remaining spine vertices larger than \(v_1\) would have to occur before the apex, because the ascending suffix ends at \(v_1\). This forces the predecessor of the apex to be \(v_{m-2}\), which cannot precede it. Thus no cycle is lost. There is at least one cycle already for any positive chosen gain: insert the apex into the increasing spine immediately after the largest selected \(i\), then close by \(v_{m-1}\to v_0\). The next spine vertex beats the apex in neither case, by maximality of \(i\) and the reserved outgoing comparison at \(m-2\). Both tournaments are strong. A prescribed positive gain \(g\) uses at most \(\lceil\log_2g\rceil+5\) vertices.

Negative gains follow by reversing the construction. Zero for either statistic is given by flipping the interior arc of the transitive two-vertex block in a three-cycle of blocks of sizes \(2,1,1\): swapping those two vertices gives an isomorphism, and both boards are strong. Rédei parity (also immediate from the odd-cycle identity) excludes odd path gains, while a triangle already exhibits odd cycle gain.

## What remains for Chan–Pak

A signed gain does not specify either endpoint. In particular gain two, even preserving a unique spanning cycle, cannot force the endpoint 7 or 21. An all-target proof needs a selector for the absolute count, or for a gain **and** an admissible baseline, with common physical contacts. The [previous anchoring program](../session244_even_gap_anchoring_20261110/PLAN.md) drew precisely this distinction. These constructions remove gain coverage as an obstruction; they do not remove the baseline constraint.

The replay verifies 180 path gains and 180 cycle gains independently by subset endpoint dynamic programming.
