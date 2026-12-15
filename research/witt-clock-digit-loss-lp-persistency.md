# Which Witt precision digits can be fixed before finding the exact optimum?

The [layered precision LP](https://github.com/eliottcassidy2000/math/blob/5ed5fadbbe10df2b35bab8f234c3fe4ecc240b32/research/witt-clock-digit-loss-layered-cut-and-half-integrality.md) has half-integral vertices. A stronger reduction holds: **simultaneously fixing all integral entries of any optimal half-integral LP solution never changes the integer optimum.** In particular this reduction is available even when the original conflict graph is not bipartite.

Write \(y\) for that LP optimum and \(z\) for any feasible Boolean precision profile. Let \(z'\) use \(y\) on integral entries and keep \(z\) on half-integral entries.

* Feasibility for a monotone inequality \(z'_a\le z'_b\): an integral left-hand one forces the corresponding LP right-hand value to be one; an integral right-hand zero similarly forces the left-hand zero. If both entries are half-integral in \(y\), the inequality follows from \(z\).
* For a conflict \(z'_a+z'_b\ge1\), an integral zero in \(y\) forces the other entry to be an integral one, and if both entries are half-integral in \(y\) the inequality follows from \(z\).

Now \(y+\epsilon(z-z')\) is feasible for sufficiently small positive \(\epsilon\). Tight inequalities have either both entries integral or both half-integral. On the first kind the direction moves toward the feasible \(z\); on the second kind it is zero. Endpoint constraints move inward, and slack rows tolerate small changes. LP optimality implies \(c\cdot(z-z')\ge0\), hence \(z'\) is no more expensive than \(z\). This certifies the claimed simultaneous fixation.

Thus one can turn all integer-valued digits into hard constraints and search just the surviving half-integral ones. The argument is stronger than a rounded feasible answer: each discarded choice is certified not to be needed for at least one exact optimum. It is a statement about the pairwise precision sector; with \(h\)-way conflict hyperedges, rounding all variables of size at least \(1/h\) still gives a factor-\(h\) certificate, but this tight-equation and fixation proof no longer applies.

The accompanying replay compares the exact bipartite algorithm, on 500 seeded costed profiles, with an independent exhaustive scan over all permitted precision vectors. This is not an arithmetic-height bound for the reconstructed common frame.
