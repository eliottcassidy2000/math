# One marked guard bank reads the multivariate Tutte polynomial

The [deletion-polynomial readout](https://github.com/eliottcassidy2000/math/commit/1d312f44841fded0daf91df923a99a51152ac832) counts transversals and hence independent sets after a reversal. There is a different readout of *selected masks*: a palette register and named edge registers give the whole graph random-cluster polynomial from one bank, not one bank per palette size. This uses the [signed CNF wheel compiler](https://github.com/eliottcassidy2000/math/commit/8b63fe5d774fbd9cfd5b6ba900bc5718995eb8dd). No graph structure is inferred from prime adjacency.

For a graph \(G=(V,E)\), \(n=|V|\ge1\), construct a strict five-gap bank with designated registers for a binary palette size \(q\) and one bit \(e_f\) per edge \(f\). Write \(A=\{f:e_f=1\}\) and \(k_G(A)\) for the number of components of \((V,A)\), counting isolated vertices. Normalize out the unmarked reserve/padding bits. For every \(1\le q\le n+1\) and every prescribed \(A\), the number of admissible masks in that fiber is
\[
 q^{k_G(A)}.
\]
This is an exact count under arbitrary edge pinning, not only a marginal on the number of edges.

## One bounded-incidence formula

Use \(b=\lceil\log_2(n+2)\rceil\) bits each for \(q\) and for each vertex's color \(c_v\). Impose \(c_v<q\) as an unsigned numerical comparison, and impose \(c_u=c_v\) for each edge \(f=uv\) with \(e_f=1\). The conditional equality at each bit \(j\) uses two length-three clauses
\[
 (\neg e_f\vee\neg c_{u,j}\vee c_{v,j}),\qquad
 (\neg e_f\vee c_{u,j}\vee\neg c_{v,j}).
\]
A ripple comparator uses \(O(b)\) Boolean gates per vertex; encode each gate by the full equivalence with its output, and pin the final less-than bit. Every input extends to its gate wires in exactly one way if the prescribed tests pass, and in no way otherwise. In particular, the auxiliary registers introduce no color-dependent multiplicity.

Bound occurrences by replacing any reused variable by one copy per occurrence and adding a cycle of implications through all those copies. The copies are then equal, not independent. Mark just one physical copy whenever the bit is part of the prescribed palette or edge register. These replacements preserve exact assignment counts, and every clone now occurs at most three times. The number \(M\) of formula variables and clauses is \(O((|V|+|E|)\log(n+2))\). Apply the signed wheel theorem with \(R\) a sufficiently large fixed power of \(M\); it gives the bank in span \(O(R(\log R)^{8/5})\). Its deterministic polynomial-span variant also applies if algorithmic construction is desired. If the compiled formula has \(n_{\rm form}\) Boolean variables, the original wheel count must be divided by \(2^{R-n_{\rm form}}\); no extra factor comes from coloring gates or duplicated occurrences.

On fixed \((q,A)\), an admissible coloring is constant on each connected component and otherwise arbitrary among the \(q\) binary codes \(0,\ldots,q-1\). This proves the count. In particular the \(q=2\) slice with the full individual names already recovers the graphic-matroid rank function \(n-\log_2(\text{normalized fiber count})\).

## Polynomial readouts

Give each admissible mask the weight \(\prod_{f:e_f=1}w_f\), and sum at a fixed palette size. The normalized result is precisely [Sokal's multivariate Tutte / Fortuin–Kasteleyn polynomial](https://arxiv.org/abs/math/0503607)
\[
 Z_G(q,\mathbf w)=\sum_{A\subseteq E}q^{k_G(A)}\prod_{f\in A}w_f .
\]
The \(n+1\) palette settings are evaluations of a degree-\(\le n\) polynomial in \(q\); interpolation is exact without changing any residue chart. Equivalently, when all weights equal \(w\), one only needs the Hamming weight of the marked edge register, not the edge identities, at every palette setting to recover the ordinary Tutte polynomial. The conversion is
\[
 Z_G((x-1)(y-1),y-1)=(x-1)^{k_G(E)}(y-1)^n\,T_G(x,y).
\]
Putting all \(w_f=-1\) reads the chromatic polynomial: the sum over edge registers of a fixed coloring is zero as soon as a monochromatic edge can be included, and is one otherwise. The construction gives a representation of these counts, not a claim that the weighted wheel sum is efficiently computable.

For the tournament's unoriented four-vertex carrier \(K_4\), the 64 edge-register settings give
\[
 Z_{K_4}(q,w)=q^4+6q^3w+15q^2w^2+(4q^2+16q)w^3+15qw^4+6qw^5+qw^6.
\]
The three-edge masks split into four triangles and sixteen spanning trees; the count read distinguishes those two outcomes (\(q^2\) versus \(q\)) without changing the guard bank. This is a carrier-graph comparison, not a statement that tournament orientations themselves supply connected-component counts.

## Atlas transfers

- [Tree gauge versus chord](https://github.com/eliottcassidy2000/math/commit/a3ba4157de135e72878977d99f8900081465bbe6) distinguishes equality transport along a selected spanning tree from the effect of adding a chord. Here each component contributes one color choice, and a chord internal to it adds an edge weight but no color constraint.
- [Joint shadow surplus](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) keeps each physical name at its multiple contacts. The implication cycles here let one marked edge bit govern all color-bit equalities without introducing extra free choices.
- [The marked primary filtration](https://github.com/eliottcassidy2000/math/commit/c4e837847694e7ae4283a45ebdc718db623ccb7a) illustrates reading all strata by changing a parameter while retaining the same model. Here the palette setting is the parameter, and keeping it recovers component counts even after aggregating edge weights.
