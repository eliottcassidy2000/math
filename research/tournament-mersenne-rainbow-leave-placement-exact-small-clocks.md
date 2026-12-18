# Every rainbow leave occurs on Mersenne clocks through nine steps

The [necessary Mersenne rainbow-leave structure](./tournament-mersenne-all-optimal-progression-leaves-rainbow.md) is also sufficient at m=3,5,7,9. For each cyclic ordering of the m binary steps, there is **exactly one** optimal progression packing whose leave is that ordered cycle at a specified translation. In particular **all 744** of the 31-label candidate rainbow pentagons in [Euler's necessary census](./tournament-31-maximal-progression-leaves-rainbow-pentagons.md) occur. Similarly the 127-site clock has 127·720=91,440 optimal packings per unit-distance clock. The general existence statement at larger odd m is not asserted here.

## Exact inversion by layer recurrence

Write N=2^m−1, d_i=2^i, and let F_i(s) be the indicator that the progression of step d_i and midpoint s is selected. Let E_i(s) be the target incidence, either zero at the hole for that distance or one otherwise, of the pair {s,s+d_i}. With T acting by (TF)(s)=F(s+1),

    E_i = (I+T^(d_i)) F_i + T^(d_(i−1)) F_(i−1).

The coefficients are actual pair starts. The long pair from the previous layer contributes at midpoint s+d_(i−1), so this equation counts each type of incidence exactly. Solve backwards for each successive F. A full wrap when m is odd gives

    (2I+J) F_0 = R,

where R is the full recurrence run started from F_0=0, and J sends any vector to its constant coordinate sum. Indeed the shift exponents around the wrap sum to zero mod N and ∏(1+t^(2^i))=Σ_{j=0}^N t^j=I+J for t^N=1. Thus any solution is unique. For a rainbow leave the layer count is fixed at k=(N−1)/3, so the only candidate is F_0=(R−k)/2. Test that all coordinates of F_0 and the other reconstructed layers are binary. If they are, the recurrence realizes every prescribed pair exactly. Its completion around the cycle follows from the full-wrap equation; equivalently F_0's sum is k.

## Why the tested order list is exhaustive

All edges of a rainbow leave can be oriented along their positive binary distances (the previous rigidity proof). Partial sums of any nonempty proper segment lie strictly between 0 and N, so any ordering indeed defines a simple m-cycle. Choose its unique step-one edge as the first and translate its starting point to 0. The remaining order is an arbitrary permutation; there are (m−1)! possibilities, and the translation can be restored uniquely from the step-one start. The [standalone replay](tournament-mersenne-rainbow-leave-placement-exact-small-clocks-replay.js) checked all 2,24,720,40320 normalized orders at m=3,5,7,9 respectively, and every reconstructed packing passed. This establishes finite sufficiency, not a general all-m binary-coefficient theorem.
