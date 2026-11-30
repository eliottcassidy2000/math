# A cubic cover separates the six-vertex prime-cycle twins

A prime cycle here is a primitive directed closed walk up to cyclic rotation. Vertices may recur, and the orientation of a tournament makes immediate backtracking impossible. The reciprocal zeta is \(D_T(u)=\det(I-uA_T)\). Equality of this polynomial implies equality of the primitive counts at every length by Möbius inversion of the power traces. [Mizuno–Sato](https://doi.org/10.1016/S0024-3795(01)00318-4) · [Inherited exact six-site witness](../prime_cycles_gauss_chanpak_20261129/README.md) · [THM-1780, corrected spectral boundary](../../../01-canon/theorems/THM-1780-H-leaves-the-spectral-ladder-at-n6.md)

**PROVED and FINITE-EXACT.** In increasing lexicographic unordered-pair order the bitmasks 73 and 83 (a set bit reverses the increasing arc) give these two actual tournaments:

| mask | outgoing-neighbor masks, vertices 0 through 5 | Hamilton paths |
|---|---|---:|
| 73 | 44,53,56,50,33,0 | 13 |
| 83 | 24,53,57,50,32,1 | 17 |

The common reciprocal zeta is \(1-4u^3-3u^4-2u^5\). Both have four directed triangles and two pentagons. Only the second has a disjoint pair of triangles, accounting for the four extra Hamilton paths by the odd-cycle packing formula. [Grinberg–Stanley](https://arxiv.org/abs/2307.05569)

### Two indistinguishable individual marks with distinguishable joint monodromy

Mark vertices \((i,j)=(0,1)\) in the first tournament and \((0,5)\) in the second. The edge between the two marks points toward the first mark in each. Deleting the first mark gives \(D_{-i}=1-u^3\) in both; deleting the second gives \(D_{-j}=1-2u^3-u^4\) in both. If all arcs leaving a single vertex are weighted by \(x\), multilinearity gives the complete marked reciprocal zeta \((1-x)D_{-i}+xD_T\). Thus each mark separately matches at every length and every multiplicity of visits.

Take sheets 1, 2, 3. Every arc out of \(i\) interchanges sheets 1 and 2, every arc out of \(j\) interchanges 2 and 3; the remaining arcs preserve the sheet. This is an actual cover of the directed graph. At the base vertex 0 there are directed triangles whose returns generate one transposition and a 3-cycle in each example. They are \((0,2,4),(0,3,1)\) for mask 73 and \((0,3,1),(0,3,5)\) for 83. The resulting monodromy is \(S_3\), so the cover is connected as an undirected graph, and its deck group, the centralizer of this natural action, is trivial. The lifted graph is a digraph with 18 vertices; its base is the tournament. The sign of the same return permutations also defines a two-sheet cover.

Let \(I_m,T_m,K_m\) count primitive base cycles of length \(m\) whose monodromy is respectively identity, a transposition, or a 3-cycle. Write \(P_m,B_m,C_m\) for the corresponding total primitive counts on the base, the sign double cover, and the three-sheet cover. A base prime with a permutation orbit of length \(f\) lifts to one primitive cycle of length \(fm\) for that orbit, by minimality of the base word and the first return of the sheet. With fractional indices interpreted as zero this gives
\[
\begin{aligned}
P_m&= I_m+T_m+K_m,\\
B_m&=2I_m+2K_m+T_{m/2},\\
C_m&=3I_m+T_m+T_{m/2}+K_{m/3}.
\end{aligned}
\]
In increasing length these three measurements recover the three monodromy counts uniquely. The permutation characters on the base, sign sheets, and cubic sheets, evaluated on the three conjugacy classes in the stated order, are \((1,1,1),(2,0,2),(3,1,0)\). With class sizes \((1,3,2)\) their Gram matrix is
\[
             \begin{pmatrix}1&1&1\\1&2&1\\1&1&2\end{pmatrix},
             \qquad \det=1 .
\]
Subtracting the base character from each lifted character leaves orthonormal sign and standard characters. This supplies a precise finite counterpart to projecting away the three old degeneracy maps at level 88. The representation-theoretic independence here holds before evaluating it on cycles; an arithmetic section on the cubic pullback would still have to exist and have a nonzero projection.

The marked vertices belong to three and two base triangles, respectively, in either graph. One triangle contains both marks in the first graph, and two contain both in the second. The monodromy counts \((I_3,T_3,K_3)\) are therefore \((0,3,1)\) and \((1,1,2)\). Upstairs one gets **three versus four prime triangles**. This separates the twins on their first possible nonzero prime-cycle length.

The previous divisor balance \(F=U+S\) selects \(p,p^3,p^2qr\) among ordinary integers. To use those integers as lengths take, for example, \(p=3,q=2,r=5\). The two cubic covers have primitive counts \((3,517880,7314883349868628037545)\) and \((4,521426,7314883631130632273979)\) at \((3,27,90)\). The common base counts there are \((4,517522,7314883337756749275326)\). The cover recursion shows exactly how repetitions at 2 and 3 enter these lengths. Whether an integer is balanced imposes no monodromy type: all three triangle types already occur among the two examples at the same balanced prime 3. [Divisor definitions and classification](../trijection_reset_20261020/arithmetic.md)

### How many independent marks can a strong counterexample tolerate?

**PROVED, with two finite inputs.** At every order \(n\ge21\) there are strongly connected tournaments with identical distributions of multivariate prime-cycle zetas on up to **four independently marked vertices**, and Hamilton-path count difference
\[
             37{,}214{,}856+736{,}829{,}784\cdot2^{n-21}.
\]
Here the observable is the multiset over ordered choices of distinct marked vertices. Every unmarked vertex has weight \(u\); the marked vertices have weights \(u(1+x_j)\) on departures. There is no prescribed common vertex matching across different mark choices. For these witnesses the distributions differ at **five** marks.

1. For a doubly regular tournament of order \(4t+3\), with adjacency \(A\) and all-ones matrix \(J\), \(A+A^t=J-I\), \(AJ=JA=(2t+1)J\), and \(AA^t=(t+1)I+tJ\). These imply that \(R=(I-uA)^{-1}\) is in the span of \(I,J,A\), with coefficients fixed by the order. The ordinary \(D_T\) is fixed too: on the complement of the constants \(A^2+A+(t+1)I=0\), with equally many conjugate roots. For marks on an ordered set \(S\), the determinant lemma gives the marked reciprocal zeta as
   \[
          D_T(u)\det\!\left(I-\operatorname{diag}(x_j)(R-I)_{S,S}\right).
   \]
   Thus the subtournament on the marked vertices determines the entire response. This also holds for arbitrary permutations of sheets at these vertices by the same lemma on the tensor product, replacing each \(x_j\) by its permutation matrix minus the identity and the unperturbed resolvent by \(R\otimes I\).

2. All same-order doubly regular tournaments have identical induced decks through four vertices. Every in- or out-neighborhood is a regular tournament on \(2t+1\) vertices: for an out-neighbor its local outdegree is the common out-neighbor count \(t\), and the reversed argument gives the in-neighborhood case. Each neighborhood has \((2t+1)\binom t2\) transitive triples, counted by their source, and the rest are cyclic. These counts separately determine the three four-site types having a source or sink: transitive four, source with cycle, sink with cycle. The remaining four-site type is the unique strong one. The counts of ordered versions follow by relabeling.

3. Use McKay's two order-19 tournaments in the [prior strong zeta computation](../ihara_mizuno_sato_marked_heights_20261130/README.md). Enumerating their five-subsets gives respectively **342 and 360 transitive fives**. This count is visible from the five-mark response: for any triple of marks the coefficient of \(u^3x_ix_jx_k\) in \(\log Z\) is its directed-triangle indicator. A five-set is transitive exactly when all ten indicators vanish. The data are the two published upper-triangle strings; the replay checks the design equations before using them. [McKay's tournament catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html)

4. To get every stated order, append \(r=n-21\) ordinal singletons to the core \(T\), forming \(V\); then adjoin \(a\to b\to V\to a\). This is strongly connected. For a diagonal matrix \(X\) of vertex weights and \(D_V(X)=\det(I-XA_V)\) write \(w=\mathbf1^t(I-XA_V)^{-1}X\mathbf1\). The gated reciprocal zeta equals \(D_V(X)(1-x_ax_b w)\), by a Schur complement. The determinant lemma and \(J-A=I+A^t\) give
   \[
      (1+w)D_V(X)=\det(I+X)D_V\bigl(-X(I+X)^{-1}\bigr).
   \]
   The ordinal join factors its reciprocal zeta and introduces no new cycles across the blocks. Thus the full gated response still matches for any choices of up to four marks grouped by their labeled induced subtournament in the core and the positions outside. The substitution on the right preserves the pattern of equal unmarked weights. Five-set transitivity still separates the examples by 18: all counts using at most four core vertices agree by the four-deck equality, leaving the core five-sets.

5. Let \(H(W)\) count Hamilton paths, with the empty count one, and set \(F_2(W)=\sum_S H(W[S])H(W[\bar S])\). Both multiply under ordinal join; a singleton has counts 1 and 2. In the gate, a Hamilton word either starts at \(b\) and ends at \(a\), or uses \(a\to b\) to join two possibly empty induced paths. Its count is \(H(T)+2^rF_2(T)\). The respective core pairs are \((1172695746915,40498536819492)\) and \((1172732961771,40499273649276)\), giving the displayed difference. [Earlier ungauged gate identity](../ihara_mizuno_sato_marked_heights_20261130/README.md)

Run `python3 tournament.py` here with NumPy and SymPy. The replay computes power traces via Newton identities, checks the three-sheet recursion against the actual adjacency matrices through length 90, and computes both path statistics by independent subset dynamic programming.
