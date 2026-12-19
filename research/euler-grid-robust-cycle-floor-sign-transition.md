# When robust grid faces must agree in sign

The [exact strip bound](https://github.com/eliottcassidy2000/math/blob/a91cbf5827d232636afe22613a53ce889a05780b/research/hadamard-strip-robust-cycle-floor-exact-amplitude.md) extends to a nontrivial range of rectangular grids, and gives a general lower bound outside that range. Use integer edge weights on an $a$-by-$b$ rectangle of unit faces. Every simple cycle must have nonzero signed circulation under arbitrary integer changes of magnitude at most $B$ on each edge. Let $A$ be the maximum absolute edge weight and put
$$
C=\left\lceil\frac{(4B+1)ab}{2(a+b)}\right\rceil.
$$
For the optimal amplitude one has
$$
\min\!\left(C,\left\lceil\frac{10B+2}{4}\right\rceil\right)
\le A_{\rm opt}\le C .
$$
In particular the positive uniform face circulation is **globally optimal** whenever $C\le \lceil(13B+2)/5\rceil$. This includes more than a one-face-wide strip for appropriate rectangles and budgets, and does not assume the face signs in the lower bound.

For the upper bound prescribe $4B+1$ to every face and use the [exact dual-flow budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d425948e2db962b5ed1053e27c3a31791e14f631/research/euler-planar-matching-floor-dual-flow-exact-budget.md). Every enclosed connected face set of size $s$ has perimeter at most $4s$ and thus circulation greater than the allowed perturbation of its boundary.

For the lower bound consider two adjacent faces with opposite signs. If their magnitudes are $x\ge y$, then the robustness of their six-edge boundary forces $x-y\ge6B+1$, and the smaller face must have $y\ge4B+1$. Thus $x\ge10B+2$. Hence $4A\ge10B+2$. Below the second threshold adjacent opposite signs are impossible, so all face signs agree by connectedness of the face grid. Summing the face magnitudes and bounding the exterior circulation gives $A\ge C$. This suffices for exactness when $C$ is no larger than the corrected threshold. The result is for robust nonzero circulation on all simple cycles, not a necessary criterion for a unique minimum in every named minor.
