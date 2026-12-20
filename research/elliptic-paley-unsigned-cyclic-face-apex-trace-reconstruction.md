# The unsigned cyclic-face complex reads the elliptic apex, trace magnitude and automorphisms

Credit: the [oriented Paley-apex Hasse recovery](./elliptic-paley-apex-canonical-recovery-hasse-threshold.md) by Kaczynski, [Shannon's cyclic-face surface complex](./shannon-tournament-surface-classification-and-mondrian-seam-homology.md), and [Gauss's lost-sign converse example](./gauss-marked-projection-double-mondrian-and-trefoil-trace.md). This strengthens their common finite-field reconstruction, not the elliptic RH comparison.

Let p≥7 be prime, p≡3 mod4, and f a monic cubic without F_p roots. Form the Paley tournament on F_p with an apex A beating x when s(x)=χ(f(x))=+1. Put a=−sum s(x), the elliptic Frobenius trace of y²=f(x). Retain only the unordered cyclic triples, a 3-uniform hypergraph H.

**Theorem.** Its total face number F satisfies
[
a^2=p^2-8\bigl(F-p(p^2-1)/24\bigr).
]
More strongly, A is the unique minimum-degree vertex of H, and **its degree alone** gives a^2=p²−8d_H(A). The gap from A to every other vertex is at least ceil((p−2√p)/4). Fewer face insertions or deletions than that gap cannot alter the apex decoder. The whole face set determines the tournament up to global reversal, so one original arrow determines the signed trace. Nevertheless the unsigned face complex has exactly the automorphism group of the oriented tournament.

## Proof

With k=(p−a)/2, the apex beats k base vertices. Since the base is regular, precisely k(p−k)/2 arrows point from that set to its complement. These correspond bijectively to apex faces, giving d_H(A)=(p²−a²)/8. The base contributes p(p²−1)/24 cyclic triples.

For a base vertex v, set C_v=sum_x χ((x−v)f(x)). The cyclic faces through both A and v count the x satisfying χ(x−v)=s(v), s(x)=−s(v). Expand the two indicator functions, excluding x=v (whose second factor vanishes even under the expansion), to get c_v=(p+s(v)a−C_v)/4. The monic squarefree quartic y²=(x−v)f(x) has point count p+2+C_v, including two rational points at infinity. The genus-one Hasse bound yields C_v≤2√p−1. By transitivity, each base vertex is in (p²−1)/8 base faces. Therefore
[
d_H(v)-d_H(A)=(a²-1)/8+c_v
\ge ((|a|-1)^2+2p-4\sqrt p)/8.
]
Taking ceilings gives the claimed bound. Each single face edit changes a pairwise incidence difference by at most one, so the robustness bound is immediate. This is robustness of the apex identity, not an exact trace decoder after corruption.

For reconstruction, any nontrivial proper module of the base has size at most (p−1)/2 by regularity. For any two distinct vertices x,y exactly (p−1)/2 other vertices distinguish their outgoing relations: expand the quadratic character product and use its sum −1. All those vertices, together with x,y, would need to be inside a module containing x,y; this forces size at least (p+3)/2, contradiction. Thus the Paley base is indecomposable.

A module of the augmented tournament intersects the base in a base module. The only remaining possible proper nontrivial modules are the whole base or a pair {A,v}. The former would force s constant, contrary to Hasse; the latter would force s(x)=χ(x−v) for all x≠v, so C_v=p−1, contrary to the quartic Hasse bound. This proves indecomposability.

Apply [Boussaïri–Ille–Lopez–Thomassé, The C3-structure of the tournaments, Discrete Mathematics 277 (2004)](https://www.sciencedirect.com/science/article/pii/S0012365X03002449): two tournaments with the same cyclic triples, one indecomposable, agree or are converses. Since a is odd and nonzero, a reversal symmetry is impossible: any hypergraph automorphism fixes the unique apex, while a reversal exchanges its unequal outdegree and indegree. Thus every automorphism of H preserves the original arrows. One named arrow is enough to choose between the two possible tournament orientations.

The face count therefore forgets the sign of Frobenius while the full face incidence forgets just one orientation bit and no automorphism information.

## Example

For p=7 and f=x³+3x+2, the gap is exactly one and the trace equals −1. The apex has degree six, total cyclic face count twenty. For p=3 the old apex collision shows why this range restriction matters. The gap is attained in a finite census for p=7,11,19,23,31,43,47,59, with gaps 1,2,3,4,5,8,9,11.

The count test is a direct relation between local elliptic data and tournament simplex incidence. The orientation bit is exactly the kind of mark kept by the torus-seam and gluing constructions; the equal automorphism group explains why an automorphism tower alone may never recover the trace sign. This is a finite-field statement, not a global height inequality or proof of RH.
