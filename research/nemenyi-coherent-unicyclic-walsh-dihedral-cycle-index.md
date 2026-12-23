# High-Walsh unicyclic components: signed dihedral cycle index and logarithmic singularity

Extend the [coherent-tree center criterion](nemenyi-tournament-walsh-top-spectra-parity-tree-enumeration.md) and [signed Otter law](nemenyi-even-edge-tree-otter-cancellation-asymptotic.md) to every connected unicyclic sign-compatible graph. Such a graph consists of a simple cycle of length l≥3 with a rooted tree attached at each cyclic site. Let R(z) count the rooted trees with only even rooted automorphisms, as in the tree law.

A necessary condition is that every attached rooted tree is of type R; a forbidden internal swap cannot be repaired by a cycle rotation. Orient the central cycle consistently and every attached branch outward. Automorphisms acting by rotation on the cycle reverse no arcs, while a reflection reverses precisely l oriented cycle edges. The ε=sgn vertex condition is captured by averaging the sign character over the cyclic-word stabilizer. In particular, for a rotation whose site cycles have length q, each repeated rooted block of size v contributes vertex sign (−1)^((q−1)v). A reflection swapping two blocks of size v contributes (−1)^v, and its fixed blocks contribute sign one. Root labelings can be chosen coherently across equal types; internal automorphism signs are even, so the lifted permutation sign is well-defined.

The signed dihedral cycle index consequently gives the OGF for coherent unicyclic graphs with cycle length l:
[
L_l(z)=\frac1{2l}\left[
\sum_{q\mid l}\varphi(q)R((-1)^{q-1}z^q)^{l/q}+J_l(z)\right],
]
where
[
J_l(z)=\begin{cases}
-lR(z)R(-z^2)^{(l-1)/2},&l\text{ odd},\\
(l/2)(R(z)^2R(-z^2)^{(l-2)/2}+R(-z^2)^{l/2}),&l\text{ even}.
\end{cases}
]
This signed orbit average counts each sign-compatible type once and kills every incompatible type by character cancellation. All attached-tree factors are exactly the rooted tree species already computed; no labeled tournament census is needed.

Exact coefficients of L=Σ_{l≥3}L_l through size20:
```
n=1..20:
0,0,1,1,1,3,13,29,59,148,397,971,
2324,5787,14564,36144,89537,223433,559020,1397164.
```
These were calculated by truncated BigInt polynomial multiplication of the displayed index. In particular the triangle, triangle+pendant and triangle+length-two path give the size3,4,5 boundary terms from the earlier endpoint enumeration.

## Asymptotic

The identity-rotation part q=1 of L is precisely
[
-\tfrac12\log(1-R(z))-R(z)/2-R(z)^2/4.
]
All nonidentity rotation terms are analytic beyond the tree radius ρ: for q≥2 their arguments have modulus≤|z|², and the double sum over q and cycle count l/q converges normally on a neighborhood of the disk |z|≤ρ, since R(z)=O(z) near zero and |R(z²)|<1. Reflection sums are rational analytic functions of R(z) and R(-z²) near R(ρ)=1, because |R(-ρ²)|<1. Thus the only divergent term at ρ is −½log(1−R(z)). With the rooted square-root law 1−R~c√(1−z/ρ), this gives
[
L(z)=-\tfrac14\log(1-z/\rho)+O(1)
]
with the remainder a convergent Puiseux series and no other dominant singularities. Logarithmic singularity transfer ([Flajolet–Odlyzko](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf)) gives
[
[z^n]L(z)\sim\frac{\rho^{-n}}{4n}.
]
Thus coherent unicyclic types eventually outnumber coherent trees of the same size by a factor asymptotic to √π n^(3/2)/c³, despite the tree factors' substantial contribution at small top-defect levels. They carry an essentially different singularity; a forest-only approximation cannot capture this cyclic sector.

Archive roots: [blue-line bipartite skeleton](https://github.com/eliottcassidy2000/math/commit/79cefee98909e6fb6cda10519d9aaf8c87feb252), [unicyclic path square-sum growth](https://github.com/eliottcassidy2000/math/commit/1517f7ba3de37cc2b4c60b53201d5b3274c4dccf), [triangle and pendant edge wheel](https://github.com/eliottcassidy2000/math/commit/f68bd230d18ae753d681dea5b9544d89b8f91f21). This is a genuine new connected-component factor of the high-end weighted tournament spectrum, not an open-prime conjecture result.
