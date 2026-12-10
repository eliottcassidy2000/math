# The sharp tame conductor-site threshold is codimension plus two

Let \(V=\mathbb F_p^n\), \(p\) odd, with the marked inertia hyperplane \(E\) of dimension \(r=n-1\). Let \(L\subseteq\bigwedge^2 V\) be a realizable tame obstruction space, meaning it is spanned by its simple bivectors as in the [tame Plücker theorem](https://github.com/eliottcassidy2000/math/commit/0e8553840cf0ab86ca64e6deb2a54883f07824ca). Write \(d=\dim L\), \(c=\operatorname{codim}L\).

**Theorem.** If \(n\ge c+2\) then exactly \(d\) conductor sites suffice for a surjective quotient marking with row space \(L\); there is no need for extra zero-test sites. This improves \(n\ge2c+2\) in the [previous independent-star bound](https://github.com/eliottcassidy2000/math/commit/110dd8781106fbc1574297be26c3f21b9688f0a7), and is sharp as a uniform codimension threshold: \(c=n-1\) can require \(d+1\). The proof gives a subspace minimax formula at every codimension, not only those covered by the threshold. These are arithmetic conductor counts under the existing tame realization, not claims about injectivity of the actual Habiro scalar comparison.

## 1. Two ranks on the same marked directions

For a nonzero simple row line \([z]\subset L\), let \(P_z\) be its two-plane. An allowable inertia line \([v]\) belongs to \(P_z\cap E\). If this intersection is a line there is only one choice; if \(P_z\subset E\) there are \(p+1\). Keeping the row and its chosen inertia paired matters.

For \(U\le E\) write
\[
   T(U)=\sum_{v\in E\setminus U} \bigl(L\cap(v\wedge V)\bigr).
\]
The empty sum is zero. Let \(s(L)\) be the maximum number of marked pairs whose row lines are independent in \(L\) and whose inertia lines are independent in \(E\). Then
\[
                  s(L)=\min_{U\le E}\left(\dim U+\dim T(U)\right).    \tag{1}
\]
Indeed the finite ground set consists of allowable pairs \(([z],[v])\). Use the two linear matroids represented by \(z\) and \(v\), respectively. [Edmonds' matroid intersection theorem](https://www.sciencedirect.com/science/article/pii/S0167506008708173) gives the minimum, over partitions of this ground set, of the row rank on the first part plus the inertia rank on the second. If \(U\) is the span of the second part's inertia labels, all pairs outside \(U\) have to be in the first part, whose row span thus contains \(T(U)\). Conversely group all pairs with inertia in \(U\) into the second part; the first part has row-span \(T(U)\). Taking minima proves (1).

An independent set of paired directions extends to a simple row basis of \(L\), then any missing inertia directions can be supplied by zero rows. Conversely any complete list of \(N\) sites has a row basis of size \(d\) and a basis of the inertia labels of size \(r\). Their overlap is an independent paired set of size at least \(d+r-N\), hence at most \(s(L)\). Thus the exact site count \(d+r-s(L)\) of the earlier realization theorem has the following cut form:
\[
        \boxed{\quad
        \text{sites}=d+\max_{U\le E}
                    \bigl(r-\dim U-\dim T(U)\bigr).
        \quad}                                                     \tag{2}
\]
In particular \(s(L)\) agrees with the maximum inertia rank among all simple row bases even though the minimax works with shorter independent lists.

## 2. One row through every inertia point is enough

We prove a geometric criterion stronger than the codimension hypothesis: if \(d\ge r\) and every nonzero \(v\in E\) supports at least one nonzero \(z\in L\cap(v\wedge V)\), then \(s(L)=r\).

The cuts \(U=0,E\) in (1) present no difficulty: \(T(0)=L\) by realizability and because every two-plane meets the hyperplane \(E\). For \(0<\dim U<r\), there are at least \(p^{r-1}\) projective inertia points outside \(U\) (the complement of an inertia hyperplane already has that many). Each such point has a row line in \(T(U)\) by hypothesis. A single simple row line accounts for at most \(p+1\) projective inertia points. If \(\dim T(U)\le r-2\) and \(r\ge3\), it would therefore account, even using every projective row point in \(T(U)\), for at most
\[
               (p+1)\frac{p^{r-2}-1}{p-1}
                   <p^{r-1}
\]
inertia points, a contradiction. The inequality uses \(p\ge3\). If \(r=2\), a nonempty outside star already gives the needed dimension one. Hence \(\dim T(U)\ge r-1\) for every nonzero proper \(U\), which is at least \(r-\dim U\). Every cut in (1) has value at least \(r\). This is why counting incidences of projective row planes, rather than charging up to \(c\) losses separately on a prescribed basis of stars, changes the ambient threshold.

Now \(\dim(v\wedge V)=r\), so \(\dim(L\cap(v\wedge V))\ge r-c\). If \(c\le n-2=r-1\), each star is nonempty projectively. Also \(d=\binom n2-c\ge r\) for \(n\ge3\); \(n=2,c=0\) is immediate. Thus \(s(L)=r\), proving the theorem. As a concrete boundary case, in ambient dimension four a codimension-two row space has four sites, with three independent inertia directions already carried by three of its rows.

## 3. Sharpness at the next codimension

Take a hyperplane \(H\ne E\) in \(V\) and \(L=\bigwedge^2 H\). It is spanned by simple rows and has codimension \(n-1\). Every nonzero simple element of \(L\) has its two-plane contained in \(H\): decompose \(V=H\oplus kx\) and inspect the \(x\wedge H\) component of a wedge. Consequently every allowable inertia is in \(E\cap H\), so \(s(L)\le r-1\). Conversely choose \(h\in H\setminus E\) and a basis \(v_1,\ldots,v_{r-1}\) of \(E\cap H\). The rows \(h\wedge v_i\) are independent and use those separate marked directions. Hence \(s(L)=r-1\), and exactly \(d+1\) sites are required. The gap is a missing *inertia* direction, not a failure of the Plücker rows to span \(L\).

The cut form can also be used without a codimension bound. If \(S\) is the set of inertia points that support a nonzero row, then for a proper \(U\) the count \(|S\setminus\mathbb P(U)|\) can be compared with \((p+1)(p^{r-\dim U-1}-1)/(p-1)\). A strict excess certifies that cut without enumerating any row basis. The exact formula (2) still uses actual row ranks if the incidence count is inconclusive.
