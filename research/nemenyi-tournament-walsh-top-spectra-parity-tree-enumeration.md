# Top Walsh levels of the tournament flip quotient: stable parity tails

Extend Riemann's marked Walsh spectrum of A000568. Let N=binom(n,2), k_max=N−floor(n/2). In the multiplicity-weighted quotient (not the unweighted simple metagraph) the eigenvalue 1−2k/N has multiplicity m_k from signed Walsh orbit invariants. The first three multiplicities at the upper degree endpoint stabilize to
[
(m_{k_{max}},m_{k_{max}-1},m_{k_{max}-2})=
\begin{cases}(1,2,6)&n\text{ even},\ n\ge8,\\
(1,0,5)&n\text{ odd},\ n\ge7.
\end{cases}
]
Here is a component and tree dictionary that gives any fixed top-degree deficit a stable finite enumeration.

Take the complement H of an invariant edge-support monomial. Complementing twists the stabilizer's edge-orientation sign by the sign of the vertex permutation. Thus H must be sign-coherent: for every automorphism σ, ε_H(σ)=sgn(σ), where ε_H is the product of orientation reversal signs, independent of chosen initial orientations.

## Component rule

Each connected component must itself be sign-coherent. Swapping two identical connected components, orienting corresponding edges compatibly, has ε=+1 and vertex sign (−1)^v where v is the common component size. So even-size coherent components may be repeated arbitrarily, odd-size coherent components at most once per isomorphism type. The converse follows since component permutations and internal automorphisms generate the full automorphism group.

For connected coherent trees there is a simple recursive test. Orient edges away from the center vertex, if the center is a vertex. Center-fixing automorphisms preserve all orientations. Rooted tree automorphisms are generated recursively by swaps of isomorphic child subtrees, each swap has sign (−1)^(child size). Thus at every node no odd-size rooted child type may repeat; even-size types may repeat. In the center-edge case orient all noncentral edges away from the two central vertices. Internal rooted swaps have the same rule. If the two rooted halves are isomorphic, swapping them reverses exactly the central edge and has vertex sign (−1)^(half size), so this swap is allowed exactly when the half size is odd. This is a recursive parity criterion rather than a tournament census.

Let v(H),e(H) be the size and edge count of a connected coherent graph. Including the isolate and the ordinary edge, the generating series for complementary supports is
[
\prod_{H:v\ even}(1-x^{v(H)}y^{2e(H)-v(H)})^{-1}
\prod_{H:v\ odd}(1+x^{v(H)}y^{2e(H)-v(H)}).
]
The isolate has weight y^−1 and appears at most once; the edge has weight y^0. Every other connected graph has positive weight ≥v−2. Consequently each fixed top-degree deficit stabilizes separately along even and odd n: the finite set of non-edge components has bounded total size, and the remaining matching edges fill to n.

## First three endpoint coefficients

Classify by excess 2e−v of each non-edge component. P3, P4 and the four-vertex star fail the coherence test. The admissible connected components of weight 3,4,5 are:

- weight 3: P5 and triangle;
- weight 4: P6, the 3-arm tree with lengths (1,2,2), and a triangle with one pendant vertex;
- weight 5: the 3-arm trees with lengths (1,2,3) and (2,2,2), and a triangle with a length-two pendant path.

For trees this list follows from the center rule: other trees of those sizes have an odd-subtree swap (typically two leaves), or a center swap of even-sized halves. For unicyclic graphs of size≤5, a plain even cycle admits an odd rotation preserving cyclic orientations; C5 reflection has even vertex sign but odd edge sign; a square with a pendant fails its reflection, as does a triangle with pendants on two distinct vertices. Two leaves at the same vertex also fail. The marked triangle with a single pendant path passes the reflection test. No graph with two independent cycles has such small weight.

For n even and deficit zero, all matching edges give excess0. Deficit one has total excess2, which requires one isolate (−1) plus one weight3 component, giving two choices. Deficit two has excess4: without an isolate choose one of the three weight4 components; with an isolate choose one of the three weight5 components. Thus 1,2,6 for n≥8.

For n odd, deficit zero has excess−1, one isolate plus matching. Deficit one has excess1, impossible with or without an isolate. Deficit two has excess3: choose one of the two weight3 components without an isolate, or one of the three weight4 components together with an isolate. Thus 1,0,5 for n≥7.

Independent signed cycle-index replay for n=3,...,14 produced the top five multiplicities:
```
3:  1,0,1
4:  1,1,1,0,1
5:  1,0,3,1,4
6:  1,2,4,6,12
7:  1,0,5,6,28
8:  1,2,6,24,66
9:  1,0,5,10,71
10: 1,2,6,36,153
11: 1,0,5,10,97
12: 1,2,6,38,199
13: 1,0,5,10,102
14: 1,2,6,38,206
```
Use the peer's signed edge-orbit polynomial and the permutation-cycle weight n!/z_λ to replay this table. The endpoint parity absence differs from aggregate moment multiplicities and directly derives from the named matching/odd component rule.

Three archive roots: [Pfaffian matching-vector duality](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d), [order-eleven Pfaffian pentagon](https://github.com/eliottcassidy2000/math/commit/cfd6f45e5460625ba6a91d9cb596d047a2699b36), [p-adic tree apex/moat/center](https://github.com/eliottcassidy2000/math/commit/716210cc0346a67ab1eab71856625ea6ba1c7819). This is a recursive A000568 spectral dictionary, not an open-prime proof.
