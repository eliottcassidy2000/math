# The Moore-57 near and far spectra are reflected, with exact pentagon transfer

Assume a degree-57 Moore graph contains one Hoffman–Singleton
seed \(X\). Let \(D\) be the 2500-vertex near graph, \(T\) the
700-vertex far graph, and use the same letters for adjacency
matrices. The near/far cover and footprint calculations in the
seminar give degrees 42 and 7, respectively. Then their exact
spectral relation is
\[
 \boxed{\chi_D(x)=(x-42)(x+3)^{28}(x-2)^{21}
                (x-7)^{980}(x+8)^{770}\,\chi_T(-x-1).}
\]
The 700 is even, so \(\chi_T(-x-1)\) is monic in \(x\).
This is a necessary identity for any far component profile,
not just the case of fifteen anticomplete HS copies.

**Proof.** Let \(S\) be the seed-to-near incidence and \(F\)
the near-to-far incidence. The full adjacency matrix is
\[
 \begin{pmatrix}X&S&0\\S^\top&D&F\\0&F^\top&T\end{pmatrix}.
\]
Here \(SS^\top=50I\) and \(SF=J\) (a seed site and a far site
have a unique common neighbor). The Moore identity \(A^2+A=J+56I\)
in blocks gives
\[
 SD+XS+S=J,\quad DF+FT+F=J,\quad
 F^\top F=J+56I-T^2-T.
\]
The lifted seed subspace of \(D\) gives its constant eigenvalue
42 and reflected eigenvalues \(-3,2\) of multiplicities 28,21.
For a \(T\)-eigenvector \(v\) of eigenvalue \(\lambda\ne7\),
\(Fv\) is orthogonal to the lifted seed subspace, is nonzero
by the norm factor \((7-\lambda)(8+\lambda)>0\), and has
\(D\)-eigenvalue \(-\lambda-1\).
If \(T\) has \(c\) components, the centered eigenvalue-seven
space is killed by the same norm identity.

On the orthogonal complement of these subspaces
the near-near Moore equation gives \(D^2+D=56I\),
so this remaining dimension \(1750+c\) has eigenvalues
7 and \(-8\). The trace of the reflected nonconstant far
part is \(8c-700\), while that of the lifted seed part is
zero. Solving the two multiplicity equations gives
980 copies of 7 and \(770+c\) copies of \(-8\).
Write the \(c\) additional copies as the reflections of the
far eigenvalues seven to obtain the displayed factorization.

**An exact pentagon balance.** Both induced graphs have girth
at least five. Resolve the fifth trace using the factorization
and \(\operatorname{tr}T^2=4900,\ \operatorname{tr}T^4=63700\)
(the latter is the tree four-walk count). Closed walks of odd
length five are exactly oriented pentagons starting at a
specified vertex, so
\[
       \# C_5(D)+\# C_5(T)=12{,}155{,}640 .
\]
A far vertex can lie in at most 126 pentagons: its 42 sites
at distance two each have six edges besides their parent edge,
and each internal second-layer edge gives one pentagon.
Thus \(\#C_5(T)\le17{,}640\), with equality precisely when
every far radius-two ball is an entire component, hence
each component is a Hoffman–Singleton graph.
The near graph always has at least \(12{,}138{,}000\)
pentagons, with equality in exactly that saturated profile.
The exact difference from this minimum is one tenth of the
sum, over far roots, of the numbers of edges leaving their
radius-two balls.

## Saturation also makes the edge-by-edge count exact

In the fifteen-copy OA case, let \(E\) be the distance-three
adjacency of \(D\), and let \(C\) count columns in which a
near pair's two seed symbols are adjacent in the corresponding
HS copy. The cover maps give
\[
 D E=14J-E-15I-C-15D,\qquad
 D C=90J-6(E+15I).
\]
For the first equation, the sum of column-equality matrices
is \(E+15I\). On each quotient, its product by \(D\) is the
adjacency matrix of the complementary HS graph.
For the second, complement adjacency times HS adjacency
is \(6(J-I)\) on each quotient.
Together with \(E=41I+J-D^2-D\), these imply
\[
        C=D^3+2D^2-55D-56I-28J.
\]
On a near edge the entry of \(C\) and \(D^2\) is zero;
the entry of \(D^3\) is 83 (backtracking only). Multiplying
the last equation by \(D\) and using \(DC\) shows the entry
of \(D^4\) is \(90-2(83)+56+28(42)=1156\).
Every such length-four walk between adjacent sites is simple
by girth, so **every individual near edge lies in exactly
1156 pentagons**. This verifies the global minimum by an
independent marked count and strengthens it to an edge law
in the saturated profile.
