# The exact extension for a Frobenius-invariant Hamilton cycle

**Theorem.** Let a strong tournament on at least three vertices admit an automorphism $f$ (for example Frobenius on a finite marked support). Let $d_1,\ldots,d_s$ be the lengths of the vertex orbits and $L=\operatorname{lcm}(d_i)$. Define
$
E=\prod_{\ell:\ \min_i v_\ell(d_i)<\max_i v_\ell(d_i)}\ell^{\max_i v_\ell(d_i)}.
$
There is an $f^n$-fixed directed Hamilton cycle **if and only if $E\mid n$**. In particular the least extension degree for the cycle on every strong descended tournament is $E$; the least pointwise splitting degree is $L$. Here “fixed” means the oriented cycle as a cyclic object, without a distinguished starting vertex. Rooting the cycle would require pointwise splitting.

This continues the equal-degree fixed-cycle count by Euler and the heterogeneous degree spillover by Gauss. No hypothesis on edge randomness is needed.

## Arithmetic and necessity

A cycle successor is a full cycle permutation. Its centralizer is the cyclic group it generates, so $f^n$ must rotate the cycle. Its vertex orbits must all have the same size. Their lengths are $d_i/\gcd(d_i,n)$. At a prime $\ell$, these have valuations $\max(v_\ell(d_i)-v_\ell(n),0)$: if the original valuations differ, equality forces $v_\ell(n)\ge\max_i v_\ell(d_i)$; otherwise it is automatic. This gives the stated divisibility criterion.

## The directed lifting lemma

Any semiregular automorphism $g$ of a strong tournament fixes a directed Hamilton cycle. Here semiregular means all its vertex orbit sizes are equal, say $D$. An automorphism of a tournament cannot have a vertex cycle of even length: its half-turn would reverse the edge between two opposite vertices. Thus $D$ is odd.

Write the vertices of each $g$-orbit as $(i,x)$, with $x$ in $\mathbb Z/D$ and $g$ adding one. For distinct orbits define $S_{ij}$ to be the shifts $a$ for which $(i,0)\to(j,a)$. Then $S_{ji}=-(\mathbb Z/D\setminus S_{ij})$. The quotient digraph, keeping each direction whose shift set is nonempty, is strongly connected, and between every distinct pair it has at least one direction.

Such a quotient has a directed Hamilton cycle when it has at least two vertices. For completeness, take a longest cycle; a vertex outside that cannot be inserted is either dominated by the whole cycle or dominates the whole cycle (propagate the orientation around it). If the cycle does not span, strong connectivity forces an arc from the dominated class to the dominating class: follow a path from the cycle until it first enters the dominating class. Insert the two ends of that arc on any cycle edge, a contradiction.

A cyclic order of the quotient vertices and one shift on each of its seams give a permutation that commutes with $g$. It is a full directed cycle exactly when the sum of its shifts is a unit modulo $D$. The sum is the translation on the starting orbit after one tour of the quotient.

* With at least three quotient vertices, take any quotient Hamilton cycle. If a seam allows every shift, the sum can be made any residue. The same holds if two seams each allow more than $D/2$ shifts: their shift sets sum to the whole cyclic group, by pigeonhole. Otherwise no seam is full and at most one is a strict majority. Reverse the quotient cycle. Every reversed seam is available, and at least two now have strict majorities. This case also covers $D=1$, since any available seam then is full.
* With two quotient vertices, $S_{12}$ and its complement are both nonempty by strength. They contain neighboring residues on the cyclic group, on opposite sides of the cut; using those two residues gives total shift $+1$ or $-1$. The two-vertex quotient has no strong case when $D=1$.
* With one quotient vertex, one of $+1,-1$ is an available internal shift and gives the required cycle (the original tournament has at least three vertices).

Apply the lifting lemma to $g=f^n$. This proves sufficiency and gives an explicit way to select the shifts.

## Two consequences

* For degrees $d$ and $3d$, the exact Hamilton-cycle extension degree is (3^{v_3$d$+1}). For $3\nmid d$, a cubic extension is enough for **every** strong decorated support of this form, while pointwise splitting takes degree $3d$. This is the exact replacement for degree-$d$/degree-$3d$ spillover when a coherent cyclic order is required.
* For a fixed tournament, the cycle counts at every extension are given by the same seam data. For a common residual orbit size $D$, in the group ring $\mathbb Z[\mathbb Z/D]$ put $A_{ij}=\sum_{a\in S_{ij}}z^a$; for a single orbit use the available nonzero internal shifts. Sum $\prod A_{ij}$ over directed quotient cyclic orders, counted once up to rotation, then add the coefficients at the unit residues. Every counted shift assignment is exactly one invariant successor. The $D=1$ convention is that the sole residue $0$ generates the trivial group. If residual lengths differ, the count is zero. Möbius inversion over the divisors of $L$ then gives the number of cycles of each exact Frobenius return length (divide by the length to count Frobenius orbits).

The complementary shift sets are important: keeping only the quotient directions loses the information that makes the lift span. The proof retains just that information, and uses either two majority seams or one witnessed boundary crossing.
