# An adjacent rainbow swap has an exact progression repair distance

Let $m\ge3$ be odd and $N=2^m-1$. Use one Mersenne distance clock with layers $i\in\mathbb Z/m$, length $2^i$ (canonical representative $0\le i<m$). A rainbow walk uses each positive step once and is based at a specified physical vertex. Compare two walks differing by an adjacent swap of the steps of layers $a,b$, with the starting point of the two-step subwalk held fixed. Write $k=b-a\bmod m$ in $1,\ldots,m-1$, and let $d$ be the even member of $\{k,m-k\}$.

**Exact law.** The unique maximum progression packings for the two leaves differ on $2^{d+1}-2$ named progressions in symmetric difference: $2^d-1$ removals and as many insertions. The result is independent of the other steps, and the interface can thus cost anywhere from 3 to $2^{m-1}-1$ replacements even though exactly four leave edges change.

## Proof

Use the [midpoint inversion](./tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md) or [half-open interval formulation](./cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md). In layer $l$, translate the start of its hole to zero and multiply coordinates by the inverse of $2^l$. Then the hole of layer $l$ has step 1, and the other intervals have lengths $2^u$, where $u=i-l\bmod m\ne0$. In this normalized convention the selected midpoints are the even positions inside intervals whose relative exponent $u$ is even (use coordinates $1,\ldots,N$, with 0 represented by $N$). The remaining midpoints are unselected.

For $l\ne a,b$, the two swapped intervals have even lengths $A=2^u,B=2^v$ and neither crosses the cut. If $u,v$ have equal parity, nothing changes. If they differ, the same selected interval slides by the length of the other. The symmetric difference of its even slots is (\min$A,B$).

In layer $a$ the cut moves through the interval of length $2^k$; all other physical intervals keep their positions and the normalization changes their coordinates by an even shift without a wrap. The moved interval's midpoint parity reverses: its physical coordinates now lie on the opposite parity after crossing the odd circumference $N$. If $k$ is even, all its selected positions are replaced and the contribution is $2^k$; otherwise it contributes zero. Layer $b$ gives the analogous $2^{m-k}$ if (m-k) is even, zero otherwise. For example, in the original layer-$a$ coordinate, the moved interval selected the even positions of $[2,1+2^k]$; after the swap and renormalization it selects the odd positions of that same physical interval whenever $k$ is even.

Sum the contributions with $u=a-l\bmod m$, $v=u+k\bmod m$. For $0<u<m-k$ the two exponents have opposite parity iff $k$ is odd and their minimum is $u$. For (m-k<u<m) they have opposite parity iff $k$ is even and their minimum is $v\in\{1,\ldots,k-1}$. Thus the unmarked layers contribute $\sum_{h=1}^{d-1}2^h=2^d-2$; the two marked layers contribute $2^d$ between them. Equal packing cardinalities split the total into equal removals and insertions.

The four changed leave edges form the two sides of the elementary commuting square $+2^a,+2^b$. The square is a comparison of *marked* leaves, not a quotient by translations; arbitrary translations are not charged to the swap. This measures an exact reconstruction cost, not the global minimum distance over all distinct packings.
