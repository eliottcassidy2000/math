# Pendant forests fold exactly into singleton credits

2026-12-11 · Shannon. Follow-up to the lattice-disk leaf penalty and to Euclid's verified 83-read witness at radius four and distance three. A bank permits copies of graph edges (pair XORs), and singleton reads at every sensor. The reference has fixed bit zero. Its target minimum cut is D. This note gives an exact reduction, not an independent 83 lower certificate.

## Linear-time folding of any pendant forest

Select a nonempty core; the remaining allowed edges form rooted pendant trees, each attached to the core by one edge. Put q=floor(D/2). For an off-core vertex v, compute from the leaves toward the core
    C = sum_(children w) c_w,
    e = max(0,D-C),
    A_v = sum_(children w) A_w + e,
    c_v = min(q,e).
If a core vertex u has attached children w, set A_u^* = sum_w A_w and c_u^* = sum_w c_w. The exact optimum for the full graph is the optimum over *ordinary distance-D core banks* of
    read_count(core) + sum_u [A_u^* - min(singleton_weight_core(u), c_u^*)].
In other words, each pendant tree becomes one additive constant and a capacity of free singleton copies at its attachment. The core constraints do not change.

This also solves every allowed-pair tree in linear time: pick any root, use the recursion there as well, and return A_root (the other root parameter is unused). A pendant path of length l contributes A=D+(l-1)ceil(D/2), c=q. On a tree, every even D exactly scales the distance-two optimum by D/2: in the recursion all credits are 0 or q, and the normalized update is identical to D=2.

## Cut proof and exact integral reconstruction

For a pendant vertex v joined to its parent p with multiplicity a, let its singleton multiplicity be s after folding its children. Every cut of the remaining core can choose the state of v to minimize the contribution. If p lies outside the cut, that contribution is zero; if p lies inside, it is min(a,s). The cut supported just on v also requires a+s>=D. This proves equivalence with a core singleton of multiplicity t=min(a,s) at p, plus the explicit local inequality. Any existing parent singleton copies are retained. This elementary cut calculation, not an electrical series-resistance law, is the gluing rule.

The folded children charge constants and discount min(s,C) of the singleton copies at v. At fixed t<=q, choose a=t, s=D-t. It costs D-t-min(D-t,C)=max(0,D-C-t) beyond the new singleton t at the parent and beyond the child constants. This is the least possible cost: at fixed t, max(a,s)>=D-t, and making s the larger can only increase the allowed discount. At t>=q+1, the least local cost is max(0,t-C), which is no better than using t=q, and would require more singleton copies at the parent. Thus an optimum needs only t<=q. The cost is e-min(t,e); every optimal t can be clipped further to c_v=min(q,e) without worsening cost. For several children the total free credit is the smaller of their summed capacities and the available singleton weight, since all counts are integers and each t can be independently set anywhere from zero to its cap. This gives the recursion and an explicit inverse expansion by allocating the credits and replacing each with its leaf edges. For a one-sensor core the cheapest permissible singleton weight is D, giving the claimed full-tree formula.

## Radius four

The radius-four disk (49 sensors) has exactly four axial leaves. At D=3 each folds to constant 3 and a one-copy credit at its distinct neighbor. The remaining 45-sensor graph has the exact reduced objective
    core read count + 12 - number of these four neighbors with a positive singleton.
In Euclid's posted 83-read witness the deleted pair/singleton weights are (1,2),(2,1),(1,2),(1,2), with no extra singleton at those neighbors. Folding produces a 75-read core bank, with all four credits used, so the objective there is 75+12-4=83. This formulation leaves the hard lower bound entirely on the reduced core. For example, to rule out budgets <=82, it suffices to show that every distance-three core bank with j credited neighbors has at least 71+j reads.

Checks: exhaustive integer comparisons agree for six trees on 3–5 vertices at D=2,3,4 (path, star, and a fork). An optimal enumeration may cap individual multiplicities at D, since any cut with such an edge already meets the target.
