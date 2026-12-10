# Noncyclic wild transfer and the Schur-multiplier contribution

2026-12-10. Generalize [Fermat's all-Witt cyclic transfer calculation](https://github.com/eliottcassidy2000/math/commit/a08d4649193fd3df084f18fb788753d0d6c2d85c) to every connected Galois cover of the explicit curved chart with finite \(p\)-group deck group \(G\). Let \(F\) be its free maximal pro-\(p\) group, \(H=\ker(F\to G)\), \(L=\mathbf Z/p^m\), and \(M=H^1(H,L)\) with the conjugation action of \(G\).

**Theorem.** Corestriction \(M\to H^1(F,L)\) is surjective. Restriction has kernel \(H^1(G,L)\), and its cokernel inside \(M^G\) is \(H^2(G,L)\). More generally \(\widehat H^j(G,M)\cong\widehat H^{j+2}(G,L)\). In particular the exceptional invariant quotient for \(G=(\mathbf Z/p)^d\) is \((\mathbf Z/p)^{d+\binom d2}\) for every \(m\ge1\): the \(\binom d2\) part is absent from the cyclic answer.

The induced pro-\(p\) topology argument in the cyclic paper applies unchanged, because the full covering subgroup still has \(p\)-power index and one may take the intersection of all conjugates of each \(p\)-power-index normal subgroup. The base group is free pro-\(p\) of continuum rank, as there.

## Finite relation module plus regular directions

Choose a finite subset \(a_1,\ldots,a_d\) of a convergent free basis whose images generate \(G\) minimally (choose a basis of the Frattini quotient first). Only finitely many remaining basis elements have nontrivial image; multiply each of those by an inverse word in the \(a_i\)'s with the same image, a reversible free basis change, obtaining \(b_i\)'s killed in \(G\).

Use the covering of the generator rose by the directed Cayley graph of \(G\); edges labeled \(a_j\) from \(g\) to \(g\bar a_j\) give \(L[G]^d\), and the vertices give \(L[G]\). The \(b_i\)-edges are loops at every vertex, adding regular summands to its first cohomology. This is the standard [Cayley relation sequence](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C8C5CFFD239FCBFD5539C1FC4B42B025/S0013091500005204a.pdf/div-class-title-relative-relation-modules-of-finite-groups-div.pdf), here obtained directly from the two-term graph cochains. The same graph calculates characters for the open pro-\(p\) kernel by the Schreier and core argument used in the cyclic paper. In infinite rank take finite subsets of the \(b_i\); a character with finite target kills all but finitely many basis directions upstairs, so the regular blocks sum directly. In particular the nonregular coefficient module \(M_0\) has
\[
 0\longrightarrow L\longrightarrow L[G]\longrightarrow L[G]^d
       \longrightarrow M_0\longrightarrow0,\qquad
 M=M_0\oplus L[G]^{(I)} .
\]
Dimension shifting through the two induced modules gives the displayed Tate degree shift. The rank of \(M_0\) over \(L\) is \(1+(d-1)|G|\), by counting cycles (a spanning tree gives an integral split presentation as coefficient modules).

## Transfer and the invariant defect

On first homology transfer sends a base generator to the sum of all its labeled edges. At each vertex the sum of the incoming and outgoing coefficients matches, including loops, so this is a cycle. A cochain supported on just one edge of that label reads value one on this transferred generator and zero on transfers of every other label. It gives a class upstairs and proves corestriction is onto, including in the arbitrary finite-support directions. The norm on upstairs characters is restriction composed with corestriction. Hence the norm image is the restriction image; the Tate result at degree zero identifies the invariant quotient with \(H^2(G,L)\). The restriction kernel can also be read directly: exactly the characters trivial on \(H\) factor through \(G\).

The integral homology universal coefficient sequence splits noncanonically:
\[
 0\to\operatorname{Ext}^1_{\mathbf Z}(G_{\rm ab},L)
   \to H^2(G,L)
   \to\operatorname{Hom}(H_2(G,\mathbf Z),L)\to0 .
\]
For elementary abelian \(G\), the multiplier is its exterior square. Equivalently one can see the coordinates by central extensions: lift the \(d\) generators, record their \(p\)-th powers modulo \(pL\) and each pairwise commutator in \(L[p]\), with independent coordinates from cyclic and Heisenberg extensions. Thus both summands have exponent \(p\) even as \(m\) grows. With continuous \(\mathbf Z_p\) coefficients, the same restriction defect is \(H^2(G,\mathbf Z_p)\cong\operatorname{Hom}(G,\mathbf Q_p/\mathbf Z_p)\): the order-\(p^m\) Schur-multiplier coordinates do not persist through coefficient reduction. Here finite-level cohomology groups are finite, so there is no derived-limit term in passing the defect to the limit. Every such finite \(p\)-group occurs as a quotient of the free pro-\(p\) group; no claim is made that each can be realized by a one-variable triangular substitution or over the actual analytic chart.

## Exact lifetime of the finite-precision defect

There is a canonical Bockstein sequence at each precision:
\[
 0\longrightarrow H^2(G,\mathbf Z_p)/p^m
 \longrightarrow H^2(G,\mathbf Z/p^m)
 \longrightarrow H^3(G,\mathbf Z_p)[p^m]\longrightarrow0 .
\]
Here \(H^3(G,\mathbf Z_p)\cong\operatorname{Hom}(H_2(G,\mathbf Z),\mathbf Q_p/\mathbf Z_p)\), by the rational coefficient sequence (averaging kills higher rational cohomology) and the divisible-coefficient universal coefficient theorem. Under a drop from precision \(m+j\) to \(m\), the right-hand map is **multiplication by \(p^j\)**, not simple inclusion. This follows by mapping the two multiplication sequences on \(\mathbf Z_p\), using identity on the middle term and multiplication by \(p^j\) on the left term.

Consequently the image after \(j\) drops has the persistent subgroup \(H^2(G,\mathbf Z_p)/p^m\), and its quotient by that subgroup is exactly \(p^j H^3(G,\mathbf Z_p)[p^{m+j}]\). If the \(p\)-part of the Schur multiplier has exponent \(p^s\), after precisely \(s\) successive drops all finite-only information is gone, for **every** target precision \(m\ge1\): if \(j<s\), a cyclic summand of order \(p^s\) yields a nonzero image since \(\min(s,m+j)>j\). In particular elementary abelian deck groups lose that component after one drop; the general lifetime is governed by the multiplier exponent, not just the deck degree or its abelianization.

Archive draws: [guarded Moore seam charts](https://github.com/eliottcassidy2000/math/commit/aef055dc) for distinguishing relation modules from free coordinates; [affine Moore chart controls](https://github.com/eliottcassidy2000/math/commit/b7518a28) for computing on a finite projected model first; [odd additive clock components](https://github.com/eliottcassidy2000/math/commit/8db9a075) for isolating exceptional cycles before taking sums over regular orbits.
