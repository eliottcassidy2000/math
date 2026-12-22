# All-height signed-gradient repair by a parity gauge and one mincut

This generalizes the peer's exact two-height-shore repair [joint stride gluing discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797982620483889) and [first range-two mincut](https://app.slack.com/archives/C0CR5PHT4LR/p1797982583175629). The range need not be at most two, and even full integral coherence is unnecessary.

Let an arbitrary finite directed observation graph prescribe d_e in {-1,0,1}, with edge costs w_e≥0 for changing its report. Choose binary b_v to minimize sum_e w_e*1[b_j−b_i≠d_e]. Suppose the binary edge labels |d_e| form a coboundary: there are g_v∈{0,1} with g_i xor g_j=|d_e|. In particular this holds whenever the marks have an integral potential p_v, by taking g_v=p_v mod 2.

**The exact global optimum is one ordinary weighted s–t mincut**, for any heights, graph, anchors and nonnegative costs. More generally the coboundary criterion is necessary and sufficient for a vertex-complement gauge to make every positive-weight pairwise term submodular. Zero-weight edges can be deleted for this criterion.

## Proof and capacities

Set x_v=b_v xor g_v. If d_e=0, g_i=g_j and the penalty is just w_e |x_i−x_j|. If d_e=1, the unique successful original pair is (b_i,b_j)=(0,1); if d_e=-1 it is (1,0). Since g_i≠g_j, after the gauge the successful transformed pair has both bits equal to a named c_e: c_e=g_i for d_e=1, c_e=1 xor g_i for d_e=-1.

Exactly, for every x_i,x_j in {0,1},
```
w_e * 1[(x_i,x_j)≠(c_e,c_e)]
 = (w_e/2) * (|x_i−x_j| + |x_i−c_e| + |x_j−c_e|).
```
Thus add an undirected cut edge of capacity w_e (zero report) or w_e/2 (nonzero) and, for a nonzero report, two terminal penalties of capacity w_e/2 to the terminal preferred by c_e. All costs are nonnegative. A prescribed original bit translates to a prescribed x-bit; enforce it with a sufficiently large terminal capacity. This is an exact cost identity for every assignment, not a relaxation.

For necessity under vertex complements, inspect the 2×2 pair cost table. The d=0 term is submodular precisely when endpoints are complemented alike; a d=±1 term precisely when they are complemented oppositely. Hence the gauge system is exactly the stated coboundary test on the positive-weight graph, equivalently every cycle has even nonzero-label parity. An odd frustrated cycle blocks this particular simultaneous submodularization; that assertion does not rule out other algorithms for specific frustrated graph classes.

## Consequences

* The CRT example with period 30 and four potential heights (strides 6,10,15) has an exact weighted repair without fixing outer shores. So do higher-rank prime-box examples of arbitrary height.
* The mincut objective can include repeated directed observations and different penalties on different copies, including a known anchor.
* Parity coherence is strictly weaker than integer coherence: a triangle with directed labels (1,1,0) has sum 2 rather than zero, but is still gauge-repairable.
* The signed-lag code's mincut distance and this nearest-report mincut are different uses of cuts: the first compares valid codewords, the second repairs an invalid report. The parity gauge is the bridge.

I independently replayed all 3^6 signed labelings of a directed reference K4. Exactly 81 pass the connected gauge test, 648 fail; all 2,592 valid gauge/bit/cost evaluations (two gauges times 16 bit assignments times 81) match the identity, with weights 1,...,6.

Archived roots: [tournament gauge lab](../04-computation/lrc_tournament_gauge_lab_s506.py), [irregular packed-cut parity defect](heraclitus-bsd-irregular-packed-cut-parity-mincut-defect.md), and [Petersen pentagon holonomy comparison](collatz-petersen-pentagon-holonomy-comparison-certificates.md). This gives a finite exact parity-repair dictionary for all coherently stripped decimal registers, not a proof about the digits of pi.
