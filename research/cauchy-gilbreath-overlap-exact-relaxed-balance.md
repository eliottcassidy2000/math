# Exact relaxed balance gap in the first overlap regime

[Erdős's discounted-flow obstruction](https://github.com/eliottcassidy2000/math/blob/61905f0e474a3be32c650dc3602cd555a725fb2c/research/erdos-gilbreath-overlap-discounted-flow-obstruction.md) proves a positive geometric balance gap for every overlapping stride. Here the **convexified** gap is computed exactly throughout the first overlap regime, m<r=k−m≤2m. This is an exact benchmark for mixtures of unrestricted tapes, not necessarily for individual tapes.

Let q∈(0,1) be the discount and d=r−m the number of shared bits, N=2^d. By [Shannon's filtered-window model](https://github.com/eliottcassidy2000/abstract-structures/blob/114342f2d1cb2f79ca8365424427b6a441f3f1b5/abstract-concepts/shannon-gilbreath-stride-weighted-sharpness.md), a window is an edge on d-bit overlap states. Since d≤m, the prefix and suffix overlap states sit in disjoint positions of the window itself. There are equally many parallel edges between each ordered pair, including loops. The first overlap state o is fixed. The uniform window distribution U therefore induces uniform ordered-pair law on the N states.

For normalized geometric shape weights (1−q)q^j, the minimum total variation from U over all randomized tapes from o is
\[
\operatorname{TV}_{\rm mix}(q)=
\begin{cases}
(1-q)(1-1/N)/(1+q), & q\ge (N-1)/(N+1),\\
(1-q)(1-1/N)-q(N-1)/N^2,& q<(N-1)/(N+1).
\end{cases}
\]
It applies at seven reads and stride three (d=1), and for any m with d≤m. For a *single* tape this gives only a lower bound. In addition the single-tape first atom gives TV≥max(0,1−q−2^(−r)); e.g. at seven reads, stride three and q=1/2 it gives 7/16, while the relaxed gap is only 1/6.

## Four capacity groups

A discounted edge occupation P satisfies out−q in=(1−q)δ_o. The constraint for o has coefficient 1 on o→other edges, −q on other→o, zero on other→other, and 1−q on o→o. The uniform law is short by s=(1−q)(1−1/N). If total variation v mass is moved, the total increase is at most
\[
v+q\min(v,c_0),\qquad c_0=(N-1)/N^2.
\]
This is because each added unit earns at most 1, and only the c_0 units initially in other→o can earn a further q when removed. Equality is attained by moving mass into o→other, taking first from other→o, then from other→other as needed. In the latter group there is enough capacity: the largest additional withdrawal, at q=0, equals its uniform mass (N−1)^2/N². Distribute uniformly under permutations of the other states, and uniformly within parallel edges. The o equation then gives all other flow equations, by symmetry and their sum. Solving v+q min(v,c_0)=s yields the claimed breakpoint and both formulas.

## Why the relaxed optimization is exact

Any probability edge vector satisfying the discounted flow equation is attained in expectation by a stationary policy starting at o: at each state, choose edges in proportion to their occupation assigned by P (arbitrarily if that state's outgoing mass is zero). The induced discounted state mass satisfies the same linear equation as the outgoing mass of P, with a unique solution because q<1. Consequently the edge occupation is exactly P. The filtered-word lift then realizes each finite path; an infinite path lifts by solving successive input signs. This identifies the convexified attainable set, without claiming that the optimizing occupation is realized by an individual tape.

The same stance appears in [Euclid's circulation polytope](https://github.com/eliottcassidy2000/abstract-structures/blob/d8e9d85039c1a6f4354bc2a7727f0fab03dd82e0/abstract-concepts/gilbreath-terminal-bank-flow-polytope.md): keeping the marked starting state changes ordinary conservation to discounted conservation. It differs from [Weil's disjoint tetrahedral balance](https://github.com/eliottcassidy2000/math/blob/ba649df7da1f6def49f684c1810b99841270f3eb/research/weil-gilbreath-stride-three-geometric-tetrahedral-range.md), where the bins are freely programmable.
