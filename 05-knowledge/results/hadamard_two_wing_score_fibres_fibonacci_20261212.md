# The one-unit score fibre is exactly Fibonacci

Companion to [the positional score charge](./hadamard_two_wing_carousel_exact_charge_20261212.md). Fix the two named transitive wings, compare with their concatenated carousel C, and orient every discrepancy as it was oriented in C (from higher to lower potential). The positive deviations of T are the net *inflows* of this discrepancy digraph, and the negative deviations the net *outflows*. All discrepancies form a DAG.

**Exact score fibre.** Give every eligible cross-arc u→v of C capacity one, and every forced within-wing discrepancy lower and upper capacity one. The tournaments with a prescribed deviation vector δ are in bijection with integral flows of net inflow δ on this network. This follows by reversing precisely the selected arcs of C; no choice remains inside either transitive wing. Thus min and max distance to the named C at a prescribed score vector are unit-cost min/max flow problems, not orientation searches. The exact distance polynomial is the Laurent coefficient of z^δ in
```
product over forced u→v of (t z_v/z_u)
  times product over cross u→v of (1+t z_v/z_u).
```
The product stores exactly the dependence between positions that a surplus-only score histogram hides. Any chosen discrepancy digraph decomposes into P descending directed paths, by balancing at interior vertices and terminalizing the excess incidences.

**One-unit classification.** For balanced wings (a,b)=(m+1,m), the marked potential order is A₀,B₀,A₁,B₁,…,A_m. Suppose P=1 and the negative terminal is d positions above the positive terminal. The discrepancy digraph must be one directed path between them: subtract the one routed unit and a nonempty residual conserved subgraph in a DAG is impossible. Edges are exactly the descending opposite-wing pairs, so the path is a composition of d into positive odd jumps. Every such composition is valid and gives a distinct orientation. There are F_d, where F₁=F₂=1. With the length retained the exact polynomial is
```
sum over 1≤k≤d with k≡d mod 2 of binomial((d+k)/2−1,k−1) t^k.
```
The formula distributes (d−k)/2 as k nonnegative half-jumps. Equivalently its generating function over d≥1 is t x/(1−x²−t x). Conversely if the terminals are in the wrong potential order, the fibre is empty. The case d=2m gives the maximal named repair at P=1, and the sole path of length 2m is the alternating chain using all positions. The same terminals support F_(2m) labelled boards, with different repair choices, despite identical scores.

For unequal wings write q=a−m−1. The prior lower bound P≥q(q+1)/2 leaves only q=1 at P=1. Its sole mandatory arc in the discrepancy digraph goes from A_(m+1) to A₀, the two extreme potentials. The unique discrepancy path must be just that arc, so there is one board for its forced score vector and none for any other. For q≥2 there is no P=1 board.

This Fibonacci reading concerns the number of labelled two-wing orientations in a score fibre, not the number of Hamiltonian paths in one tournament. It gives an exact local analogue of storing a signed address rather than just the size of a fibre.
