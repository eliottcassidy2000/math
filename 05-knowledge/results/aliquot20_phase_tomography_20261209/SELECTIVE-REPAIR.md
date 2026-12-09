# Selective quarter-turn transport: measure only the remaining circulations

**Constructed and replayed, 9 Dec 2026.** Keep two joint edge-and-node histograms one quarter-turn apart at every order. Use them first, then ask for exactly as many additional linear mass readings as the received histograms still leave free. No general change of lag or storage of all phases is needed. Through order seven there is a one-bit conditional protocol, and a second implementation combines simple clock-parity bits with a much smaller paired-label readout.

This joins the [two-view tomography](README.md), the concurrent [marked first-return clock](../aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), the [different twenty-state observers](../radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md), the historical [observer cut/cycle split](../../../07-reflections/three-avenues-even-graph-cycle-sandpile-cut-zeta-spectrum-through-the-observer-opus-20260630.md), and the mod-41 parity reader. The common move is to turn a definite residual direction into a named readout instead of turning on a whole second data channel.

## 1. Find which phases can still occur before measuring anything extra

Let \(G\) be the bipartite graph of possible phases from the two readings, with the phase masses \(m_e\ge 0\) as edge weights. Let \(b\) be the received histogram, right signs negated, so \(Dm=b\) for the incidence matrix \(D\). Obtain any feasible assignment \(a\) from the two histograms by max-flow: source capacities are the left totals, sink capacities the right totals, and each phase edge has unlimited \(L\to R\) capacity. On the two report layers, keep all forward arcs and retain a backward arc only for an edge with \(a_e>0\).

An edge can carry positive mass in **some** feasible assignment exactly when its endpoints are in the same strongly connected component of this residual graph. For an initially zero edge that can increase, subtract the initial assignment from one where it increases. The difference decomposes into directed residual cycles, so there must be a return path. Conversely a return path permits a small positive augmentation. An already-positive edge has both directions. This is the [residual flow mechanism](https://www.cs.cornell.edu/people/eva/Network.Flow.Algorithms.pdf), here used to decide which phase labels should be touched at all.

Restrict to the resulting live graph \(G_b=(V_b,E_b)\). Keep any spanning forest. Ask only for masses on complementary chords, subtract those known masses from the histograms, and recover all remaining phase masses as signed tree cuts. The number of additional scalar readings is exactly
\[
 \beta_b=|E_b|-|V_b|+\#\pi_0(G_b).
\]
The count is optimal even for adaptive **linear** readings. Average a feasible assignment witnessing positivity for each live edge. At that relative-interior assignment, the remaining affine dimension is \(\beta_b\). Each selected scalar constraint removes at most one dimension. Another assignment giving the same earlier results follows the same query path. There is no extra read for a forced-zero edge or for any bridge. The previous quarter-turn block lemma gives at most 32 phase edges per component at every order \(n\ge5\), so support and repair can be computed independently in small blocks without a global search for a new lag.

## 2. Two ways to ask the optimal number of questions

**Simple phase sign first, an exact pair only where needed.** At one left row, a parity subtotal splits the incident edges into yes and no sets. It reduces cycle dimension by exactly one if those sets remain connected through the rest of the component, and by zero otherwise. Skip a zero-rank split: an equation already redundant on the current kernel remains redundant after more constraints. After the parity pass, read one paired mass per remaining chord. Both count and role of each requested measurement are fixed by the live graph.

| Order | Phases | Selected parity subtotals | Selected paired masses | Total extra scalars on full support |
|---|---:|---:|---:|---:|
| 5 | 64 | 0 | 0 | 0 |
| 6 | 1,024 | 100, bit \(t_1\oplus t_5\) | 0 | 100 |
| 7 | 32,768 | 3,672, bit \(t_1\oplus t_6\) | 168 | 3,840 |

Bits start at zero and refer to **clock time** \(t\) starting from raw state 4, not to the digits of \(B^t(4)\). In particular the order-seven paired reader is turned on only for 168 independent directions left over after a simple parity test, not for the whole 32,768-phase context space.

**One marked yes/no pulse per routed sample.** Independently, at orders 5–7 one can choose the necessary chords on **distinct left rows**, verified component by component. In an active left row the only required bit is whether the right report is its selected partner. Inactive rows emit nothing. The two report labels uniquely identify an individual phase at the quarter-turn, so this pulse records exactly one chord mass per selected row. It does require obtaining the paired label for targeted samples, not inferring matches from unrelated marginals. If support shrinks, intersect the precomputed forest with the live graph and add back as many available chords as possible without forming a cycle. The remaining chords still have distinct left rows and still number exactly \(\beta_b\). This is one bit of tag for each routed sample, with a separate total per active row, not one scalar for the entire mixture.

## 3. Error and exact replay

For an unmarked tree edge, choose either side of its tree cut. Its reconstruction error is at most the sum of the histogram error bounds on that side plus the errors of the measured chords crossing it. The errors on measured chords fully inside a side cancel exactly. After a parity split, the positive subtotal has its own error bound, and the negative subtotal has the sum of the original row and positive-subtotal error bounds. Choose the side with the smaller bound. If the original histograms are uncertain, keep a phase unless it is forced zero for every feasible histogram in the supplied uncertainty intervals; the exact support rule is for exact input.

Run [selective_repair.js](selective_repair.js). It obtains the merged labels from the Hamiltonian paths of each representative; it then obtains support **from the histograms**, not the hidden phase weights, and checks leaf reconstruction on dense and sparse integer populations. In the replay with nonzero masses only at times divisible by five, the extra-reading count drops from 100 to **0** at order six and from 3,840 to **16** at order seven. These are counts for that specified input, not assumptions about all sparse inputs. A separate one-atom-per-component test uses zero extra readings at all three orders. The one-pulse plan is verified over every quarter-turn component through order seven; the support-adaptive, optimal scalar-count recipe itself works at arbitrary order.

The portable rule is to let the ordinary views determine the currently feasible comparison space, and to add a basis **only on its outstanding directions**. In this example the old views do all the work off the live cycle space, a repeatable arithmetic bit handles most of what remains, and a selectively paired observation finishes the job.
