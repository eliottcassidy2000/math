# One variable owner gives an exact weighted-cut law for mirror paths

Use the [mirror-owner reduction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md). Take a transitive owner tournament with smallest owner *, then 1,…,n in order, n≥1. Label the pair representatives 0 and 1. For every comparison whose owner is not *, that owner's representative 0 beats both representatives of the other pair. All middle seams prefer representative 0. Only * may reverse the preferred representative: for each j let ε_j say which of *'s representatives beats both of pair j. Write ε_0=0 for the seam at *.

Then the number F of mirror-fixed Hamiltonian paths on the doubled tournament is
```
F = 1 + 2 Σ_(0≤i<j≤n) W_ij [ε_i ≠ ε_j],
W_0i = 2^(n−i−1) (i<n),     W_0n=1,
W_ij = 3^(n−j)+1                 (1≤i, j=i+1),
W_ij = 2^(j−i−1)3^(n−j)+2^(j−i−2) (1≤i, j≥i+2).
```
In particular the maximum is exactly **1+2·3^(n−1)**. This is a count of mirror-fixed paths, not all directed Hamiltonian paths.

## Why a cut appears

Each adjacent comparison is owned by the smaller endpoint. For any pair other than *, the bit test conflicts at a local minimum (owned edge on both sides), or at the end of a descent that is also the final seam. Thus apart from the unique increasing order, a legal half-order has exactly one valley or final descent, at *. It consists of an increasing prefix A, a nonempty decreasing block D, then *, then an increasing suffix C. The peak is assigned to D. The largest element of A∪D must be in D. Put p=min D and q=min C, with q=0 if C is empty. The two tests on * agree iff ε_p≠ε_q, and there is exactly one free bit in a legal non-increasing order: the unqueried peak. The increasing order always contributes exactly one.

If C is empty, the choices for D are counted by W_0p: D contains p and also n, and all optional members exceed p. For two distinct neighboring labels i<j, sum the cases (p,q)=(i,j),(j,i). In the first case the j−i−1 middle labels each choose A or D. In the second they choose A or C. In the tail after j, if its largest non-C label is j+ell it must belong to D; the earlier tail labels each choose among A,D,C. This contributes 2^(j−i−1) Σ_(ell=1)^(n−j) 3^(ell−1) in each case. When the entire tail belongs to C, the case p=j contributes 2^(j−i−1), and the case p=i contributes 2^(j−i−2) unless j=i+1, in which case it contributes 1. Summing gives the displayed W.

## Sharp maximum and a warning about the full count

Direct finite geometric summation gives Σ_(j≠1)W_1j=3^(n−1). In the induced graph without vertex 1, the weighted degree of each remaining vertex j is W_1j, except j=2 where it is W_12−1 (when n≥2). This identity also follows by sorting the sum into indices below j, above j, and the seam 0 in the displayed weight formula. Start with the cut isolating 1. Bringing a subset A of other vertices onto its side loses Σ_(j∈A) W_1j and gains the cut inside the smaller graph, which is bounded by the sum of those smaller degrees. So isolation is optimal. Equality occurs only when A is empty or is a singleton other than 2; any larger A subtracts twice its strictly positive internal weight. For n=1 the only maximum cut separates 0 and 1.

For n=2 take ε_1=1 and ε_2=0. This gives F=7, but full Hamiltonian count **33**, by six-vertex subset DP. If every ε_j=1, the full tournament is a directed triangle with one vertex replaced by a transitive 2n-vertex block. Its count is 1+2^(2n): the unique path avoiding the exceptional arc *0→*1 plus the 2^(2n) choices of which block vertices precede that arc. Yet its mirror-fixed count is only 1+2^n, from the seam star. Thus the cut law exposes why finding a small target among the fixed paths does not settle [the Chan–Pak spectrum](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

Archive parallels: [the signed Paley folding](https://github.com/eliottcassidy2000/math/blob/13e7c819cbbae4cfce5ab1195125de79c885e67d/research/euler-chan-pak-two-orbit-self-converse-path-orbits.md) uses very different internal shores; [the marked twin-prime cover face](https://github.com/eliottcassidy2000/math/blob/a3d6ad3918810c7ada2c5713e29a56d5316459a2/research/erdos367-935-powerful-pattern-fractional-cover-exponent.md) distinguishes the global score from independent local scores; the [inverse prefix phase test](https://github.com/eliottcassidy2000/abstract-structures/blob/68443b9509fc001d715d587f71270be500e894d1/abstract-concepts/marginal-reset-graph-inverse-series-positivity-penalty.md) independently uses reflection to make an inequality sharp.
