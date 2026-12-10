# LRC(14): factor interval components on speed-adapted endpoint clocks

**Status: PROVED** as an exact decoder for components and length distribution. It does not give a uniform positive length or prove LRC. It extends the [gcd clocks for isolated times](riemann_lrc14_isolated_witness_gcd_clocks_20261210.md), with labelled coprime blocks analogous to the [odd-support factorization](cauchy_totient_support_switches_20261210/README.md) but on actual time residues.

## Start times and ownership

Order the positive integral speeds once, for tie-breaking only. At an anchor speed v, candidate starts are t_j=(14j+1)/(14v) for 0<=j<v. Retain a candidate whenever all its speed phases are in [1/14,13/14]. It is then the left endpoint of a component of the good set, since its anchored phase prevents any small move left. Every component has such a start: time zero is bad, and at each left endpoint at least one lower-threshold phase must block leftward continuation. An isolated point is a component of length zero and still has a lower-threshold phase. To count without duplicates, a start belongs to the first speed that has phase 1/14 there; when scanning v, discard starts with that phase on any earlier speed.

For an admissible start t, its component has exact length
`L(t) = min_w (13/14 - {w t})/w.`
Starting from the good window no speed wraps before it reaches the upper threshold, and the first such event ends the component. Length zero occurs precisely when an opposite contact is already present.

## The count and length filters factor in the same way

For each speed w other than v, put g=gcd(v,w), q_w=v/g and r_w=w/g. The numerator of its phase at the anchored start is
`z_w(j) = r_w(14j+1) mod (14 q_w)`
with representative in [0,14 q_w). It depends only on j mod q_w. For L(t)>=ell, the row filter is
`q_w <= z_w(j) <= 13 q_w - 14 q_w w ell.`
For an earlier owner candidate require also z_w(j)>q_w. Test the anchor's own upper bound once (it requires ell<=6/(7v)). Rows of period one can likewise be tested once.

Join two remaining rows when their periods have gcd greater than one. In each graph component B, let Q_B be the lcm of its periods and count N_B(ell) residues mod Q_B meeting all its filters. Periods Q_B from distinct components are coprime, so the number of starts owned by v with length at least ell is exactly
`v / product_B Q_B * product_B N_B(ell)`,
unless a constant filter has already failed. Indeed CRT glues the component residues; each composite residue has v/product_B Q_B lifts mod v. The labels and the phase inequalities are necessary: computing the factors separately inside a component would in general count incompatible residues.

This gives both the exact number of point and interval components and the total good measure. At ell=0 it counts all components. The limit as ell decreases to zero through positive values counts just positive-length components. Integrating the length-survival count for ell>0 and summing over anchors gives the total measure, since components have disjoint interiors. The count is a rational step function; its only possible discontinuities are the finitely many row length bounds and the anchor bound.

## A primitive family with a factored huge orbit

Let v be the product of twelve distinct primes p_i=3 mod 14 and use speeds v and v/p_i for all i, putting v first in the owner order. This speed set is primitive. The twelve row periods at v are the twelve different primes, so the anchor count uses twelve single-row factors, not a scan of v starts. For p_i=14k_i+3, its good residues j mod p_i are exactly k_i+1 through 13k_i+2 by the two inequalities on 14j+1. Neither endpoint contact is possible on that row, since p_i and 13p_i are not 1 mod 14. Thus every counted start yields a positive-length interval. There are exactly
`product_i (12 k_i+2)`
components owned by v (there may be other anchors' components).

For p_i=17, 31, 59, 73, 101, 157, 199, 227, 241, 269, 283, 311, v=9276872631168014005349833, the product is 1308003895474456660480000. This exact count uses only the twelve local residue-window sizes. The same decomposition computes any desired length cutoff. It offers no shortcut when the row-period graph is connected, and a speed not on the chosen anchor may own most of the intervals.
