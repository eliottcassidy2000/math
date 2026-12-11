# Dense report layers: a sharp overlap gap, and exact Vertex Cover hardness one below complete degree

2026-12-11. Follows Euler's degree-only regime D+1≤|S|≤2D+1 and its omitted-pair conflict graph. Even in this regime the combinatorial difficulty is real. The logarithmic dependence on overlap can be necessary for the cut/degree LP in general, while the case |S|=D+2 can encode any weighted Vertex Cover instance.

## The dense logarithmic gap

In [the crossing-layer LP example](kaczynski_crossing_clock_cut_lp_sharp_log_gap_arbitrary_distance_20261211.md) every layer on the explicit m-subset family has size D+2+m. Choose D≥m+1. Then these sizes satisfy |S|≤2D+1, so their full cut constraints are exactly enforced integrally by degree D (and the same implication holds fractionally when x_e≤1 by the smaller-side degree bound). The LP optimum remains 2 while the integral optimum is m+1. The free core pairs are in all L layers and a positive-cost root pair is in exactly L/2 layers, so the Ω(log L) gap is also Ω(log b) even relative to the maximum overlap of a positive-cost pair. This gives a worst-case logarithm at the level of the relaxation in the very regime where each layer has only local degree constraints. It is not a lower bound on the performance of every algorithm.

## Arbitrary Vertex Cover at |S|=D+2

Given a simple graph F on items 1,…,n with nonnegative vertex weights c_i, use a root r and item clocks v_i. The positive-cost reports are exactly r v_i, of cost c_i. For every edge {i,j} of F, give the layer

    {r,v_i,v_j} ∪ {D−1 private padding clocks},        |S|=D+2.

All pairs are available and cost zero except the item reports. Keep every free report; this only helps. The induced layer is then its complete graph except possibly the two root-item edges r v_i and r v_j. Omitting at most one is allowed; omitting both makes root degree D−1 and fails. All other cuts satisfy the dense degree criterion when root degree is at least D. Thus exactly the kept item reports form a vertex cover of F and the optimum costs agree. Every such abstract layer system is realized by squarefree least periods using one prime per layer. In particular the case |S|=D+2 is NP-hard even with one common arbitrary D and complete availability of pairs, using the usual weighted Vertex Cover problem.

The cut LP for this construction likewise reduces exactly to x_i+x_j≥1 at each edge of F: put all free reports at one, and the only critical vertex is the root. All other cuts then follow from the fractional dense degree implication. For a complete F on n items its unit-weight gap is (n−1)/(n/2)=2−2/n. Conversely for *any* layers all at |S|=D+2, Euler's general omitted-edge conflict graph is an exact Vertex Cover reduction, and the cut LP implies its pair inequalities. Thus the usual factor-two Vertex Cover rounding applies relative to the cut LP, and the construction shows the asymptotic gap 2 is sharp in this narrow regime. The additional local structure of actual period data would have to constrain the conflict graph to give a stronger general result.
