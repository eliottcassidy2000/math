# Frobenius semidirect products turn power reports into a bipartite cut code

The [exponent-order witness theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e494da46cf814edf785e196f29de182898dbdcfd/research/erh-power-bank-full-rank-from-exponent-witness.md) gives a full divisor bank when one element attains the exponent. A split Frobenius group gives a structurally different exact answer. Let G=H⋊K, assume every nonidentity element of K acts without nonidentity fixed points on H, let N=exp H, M=exp K be coprime, and assume H and K each attain their own exponent. Fix D_N|N and D_M|M, and put u=τ(D_N), v=τ(D_M). Then the full order-weight bank, using the powers d|D_N D_M, has rank **u+v−1**, not uv. More precisely **any selected subbank has rank u+v−c**, where c is the number of connected components (isolates included) in the bipartite graph of the selected pairs of divisors. Its exact report distance for recovering the whole ledger is the edge connectivity of that graph, zero if disconnected.

## Why powers give additive reports

Every element of Hk, k≠1, is H-conjugate to k: its orbit under H has size |H| by the fixed-point hypothesis and is contained in that coset. Thus if f is an arbitrary function of element order, the mean of f(g^d), after multiplication by |K|, is
```
A_i + B_j,
A_i = avg_(h∈H) f(ord(h^i)),   B_j = Σ_(k∈K, k≠1) f(ord(k^j)),
d=i j,  i|D_N, j|D_M.
```
The coprimality is what makes the two powers separate. The top exponent witnesses give all the A variables and all the ordinary averaged K variables independently except for the shared scalar f(1), since all other orders in the two groups are disjoint. To remove even this apparent constraint, first choose the K weights to give the desired B profile modulo constants: ordinary averages are surjective by the witness theorem, and excluding the complement's identity subtracts a constant. Then subtract the value at order one from *all* K weights, making f(1)=0 without affecting that quotient. H weights with f(1)=0 similarly give every A profile modulo constants. Finally the common constant function on all of G supplies the missing overall constant. Hence **every** additive table is attained.

Changing signs on B turns each report into an oriented difference across an edge. The vertex potentials are determined up to one constant on each connected component, giving the rank. Any nonconstant assignment changes at least as many reports as a minimum edge cut: separate two potential levels by one threshold, and every edge crossing that cut reports a nonzero difference. Conversely a two-level assignment on the sides of a minimum cut attains the bound. This uses real or rational formal order weights, not a model of possible analytic zero orders.

## Sharp number of distinct powers for errors and erasures

Set r=2t+b+1 for t arbitrary wrong and b flagged erased reports. To recover the full additive ledger, the exact minimum is
```
r=1: u+v−1;
2≤r≤min(u,v): r max(u,v);
r>min(u,v): impossible.
```
For r=1 take a spanning tree. Otherwise every vertex needs degree at least r, giving the lower bound from the larger shore. For the upper bound put m=min(u,v) and form a balanced core on two copies of Z/m with shifts 0,1,…,r−1: row i is attached to columns i through i+r−1 cyclically. Any two consecutive shifts yield a Hamilton cycle. For even r, pair shifts into edge-disjoint Hamilton cycles; each contributes at least two edges to every cut. For odd r≥3 keep shifts 0,1,2 as a cubic core and pair the remaining shifts. The shifts 0,1 form a Hamilton cycle, and a cut crossed only twice by this cycle cuts a consecutive interval on it. In the cycle order L_i,R_(i+1),L_(i+1),R_(i+2),… the shift-2 matching pairs each left vertex with a right vertex three steps forward. Choose the smaller cut interval (length ≤m). If its first vertex is right, its backward partner leaves the interval; if its first vertex is left and the interval is of size at least two, the second vertex's backward partner leaves the interval. A singleton also has its matching edge outside. Thus the cubic core contributes at least three edges. Attach each extra vertex in the larger shore to any r distinct core vertices; this preserves r-edge connectivity and attains the lower bound.

For example H=C_(31³), K=C_15 acting by the order-15 subgroup of the units modulo 31³. Its reduction modulo 31 still has order 15, so the action is fixed-point-free off the identity. Both divisor shores have size four. Of the 16 possible powers, seven suffice with no faults, eight suffice for one erasure, and 12 are necessary and sufficient for one wrong report. The graph is the same two-shore structural mechanism as the [rainbow guard cycle](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md): here a cycle repairs the first erasure, but the invariant being carried is a difference of divisor-address potentials, not prime lengths. No deduction about an off-line zero or a new prime occurrence is claimed.
