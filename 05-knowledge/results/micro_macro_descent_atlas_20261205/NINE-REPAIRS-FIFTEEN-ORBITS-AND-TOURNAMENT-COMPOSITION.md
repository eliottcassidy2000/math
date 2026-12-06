# From nine repairs to fifteen recurrent states: a composition algebra for tournaments

## Twelve of the fifteen disjointness edges have a path behind them

Index the arms of the square-sum Y on \([14]\) by \(i\in\{0,1,2\}\). Let \(L_i\) be the leaf and \(N_i\) the first site after the branch vertex on that arm. The nine repair duads from [the two-contact lemma](TWELVE-REPAIRS-FIFTEEN-DUADS-AND-TWO-PORT-SEAMS.md) are
- \(A_i=\{L_j,L_k\}\) with \(i\) the unused arm. The two rooted-at-arrival repairs distinguish whether to cut the center edge on arm \(j\) or \(k\) (paths are taken up to reversal).
- \(B_{ij}=\{L_i,N_j\},\,i\ne j\), each with a unique repaired path.

Let \(D\) have those nine duads as vertices and disjointness as adjacency. The six \(B\)'s split into two triangles, the two cyclic orders \(B_{01},B_{12},B_{20}\) and \(B_{10},B_{21},B_{02}\). Their only across-triangle edges are the three rungs \(B_{ij}B_{ji}\). Each \(A_i\) attaches to exactly \(B_{ij},B_{ik}\) and no other \(A\). Thus \(D\) has \(6+3+6=15\) edges. Its only two cliques of size three are its two triangles, so the matching polynomial in the original repair-duad graph (counting by matching size with positive coefficients) is \(1+9z+15z^2+2z^3\).

There is an **arm-equivariant bijection** from the 12 paths across all hypothetical arrival settings to the 12 non-rung edges of \(D\):
1. The unique path of a mixed repair \(B_{ij}\) goes to the edge *opposite* that vertex in its triangle.
2. The path of \(A_i\) that cuts at arm \(j\) goes to \(A_iB_{ij}\).
So 12→15 is now an inclusion into a defined incidence space, with an exact complementary set of three rungs. These are not twelve simultaneous paths in the square-sum graph at size 15; the arithmetic picks just one repair.

## A marked-duad realization of digit cubing

On the 15 edges of \(D\), rotate the edges of each of the two triangles by a chosen cyclic order of the three arms. Fix the three rungs. For the six \(A_iB_{ij}\) edges, fix both above one marked arm \(i_*\) and exchange the two above each of the other arms independently (both swaps are used). The orbit polynomial counting each orbit by its length is
\[
F(z)=5z+2z^2+2z^3.
\]
It gives the nine recurrent orbits \(F(1)=9\), the fifteen recurrent points \(F'(1)=15\), and five fixed points. This is an exact realization of the decimal digit-cube recurrent dynamics from [the finite census and matrix realization](BOW-TIE-PETERSEN-FERMAT-AND-NINE-CUBE-BASINS.md). For instance, let the three rung states receive the fixed points not congruent to 1 mod 3, namely 153,371,407. The two other fixed points \(1,370\), the two 2-cycles and the two 3-cycles can be assigned to the remaining 12 states, all residue 1 mod 3. It particularly separates the nine **vertices** of \(D\) (repair choices) from the nine **orbits of a map on its edges** (digit attractors); those are not automatically a bijective pair of alphabets.

The piecewise map is necessary if restricted to geometric symmetries of the repair graph. The automorphism group of \(D\) is exactly the arm permutations \(S_3\). The degree-two \(A\)'s are distinguished from the degree-four \(B\)'s, so every automorphism induces a permutation of the \(A_i\). An automorphism fixing all three \(A_i\) either keeps both triangles and fixes each \(B\) (a triangle contains one neighbor of each \(A_i\)), or exchanges the triangles and swaps the two neighbors of every \(A_i\). The latter fails to preserve a prism rung: \(B_{01}B_{10}\) would go to \(B_{02}B_{12}\), whose duads share \(N_2\). Thus there is no order-six graph automorphism inducing both kinds of cycles at once. Choosing a rule on the three edge strata retains precisely the distinctions needed for the recurrent dynamics; no analogous basin-tree correspondence is established.

## Three operations and what each needs from a subpiece

1. **Ordered join.** For \(A\to B\), all cross arrows point forward, so a spanning path is one spanning path of \(A\) followed by one of \(B\). Thus \(H\) multiplies. This is the scalar case, including the decomposition into strongly connected components.
2. **Module substitution.** Given a skeleton tournament \(Q\), replace each vertex \(i\) by \(T_i\), with every cross arrow prescribed by \(Q\). Now a spanning path can visit a module several times. Its compressed word has no consecutive equal symbols; successive different symbols follow an arrow of \(Q\). If symbol \(i\) occurs \(r_i\) times, the multiplicity of this word is \(\prod_i p_{r_i}(T_i)\), where \(p_r(T_i)\) counts ordered sets of \(r\) nonempty directed paths that partition the entire module (path lists rather than unordered sets). Every realization has exactly one such word and tuple. A whole composition tree can propagate the same profile: to compute \(p_s\) at a parent, use \(s\) ordered nonempty words, with separators, and apply the formula to the total number of occurrences per module across all words. Adjacency requirements apply within words, not across separators. This is recursive and independent of parenthesization that describes the same substitution.
3. **Overlap and port gluing.** For two pieces sharing a common core, agree on the core and retain the cross-arrow rectangle (or its orbit under simultaneous relabeling). With two singleton ports, this is the [double-coset relative phase and seam arrow](TWELVE-REPAIRS-FIFTEEN-DUADS-AND-TWO-PORT-SEAMS.md). An unconditioned module profile is no longer sufficient: which endpoints connect can matter, so the word description must retain endpoints or relative phases. A deletion deck with no gluing data is a measurement, not this composition.

For the cyclic skeleton \(C_3[T,\bullet,\bullet]\), there are three single-visit skeleton words and one two-visit word \(T,\bullet,\bullet,T\) in cyclic order. Therefore
\[
H(C_3[T,\bullet,\bullet])=3H(T)+p_2(T),\qquad
p_2(T)=\sum_{\varnothing\ne S\subsetneq V}H(T[S])H(T[V\setminus S]).
\]
Two five-vertex inputs with \(H=15\) give **123 and 135** after the identical composition. In colex backward-arrow bits \(01,02,12,03,13,23,04,\ldots\) their masks are 80 and 200; their ordered path-cover profiles are respectively \((15,78,198,240,120)\) and \((15,90,210,240,120)\). A 120-order certificate: let \(b\) be the number of backward steps in an order of the five vertices; to get \(r\) paths cut at all these steps and choose the remaining cuts arbitrarily, giving \(\binom{4-b}{r-1-b}\). These numbers explicitly show why a count table alone is not a recursive composition state.

## The same inclusion-exclusion algebra for duads, cycles, and observers

In the squarefree variable ring \(z_v^2=0\), a support \(S\) has monomial \(z_S=\prod_{v\in S}z_v\). Products survive exactly when supports are disjoint. Thus choose one of two terms \(1+z_{\{a,b\}}\) for each repair duad; multiply and sum coefficients of each degree \(2r\) to get the matching counts above. Repeating a vertex annihilates the proposed pair, independently of read order.

For tournaments the [Grinberg–Stanley Rédei–Berge expansion](https://arxiv.org/abs/2307.05569) says the spanning-path count is the sum of \(2^{|\mathcal F|}\) over sets \(\mathcal F\) of vertex-disjoint directed odd cycles of length at least three, including the empty set. Accordingly define the marked packing polynomial
\[
\mathcal P_T=\prod_{C\text{ odd directed cycle}}(1+2z_{V(C)})
=\exp\!\left(2\sum_C z_{V(C)}\right).
\]
Multiple cycles with the same support are distinct factors. Taking the sum of all coefficients (a linear functional, not a ring homomorphism) recovers \(H(T)\). In particular a two-triangle correction is a packing term of exactly the same kind as a pair of disjoint repair duads; if the triangles share a vertex there is no product term.

For an overlap \(V=A\cup B\) and \(J=A\cap B\), the exponent separates by inclusion-exclusion: cycles lying wholly in at least one piece give the two lists minus their overlap; cycles using both exclusive shores are new. Thus, in the squarefree ring,
\[
\mathcal P_T=\mathcal P_{T[A]}\mathcal P_{T[B]}\,\mathcal P_{T[J]}^{-1}
\exp\!\left(2\sum_{C\ {\rm crossing}}z_{V(C)}\right).
\]
The inverse exists because the overlap polynomial has constant term 1. This formula works even when cycles from different pieces share vertices: the ring, not independent multiplication of scalar outputs, checks compatibility. It identifies exactly what an overlap has not told us. For any marked set \(M\), the deletion difference
\[
\sum_{R\subseteq M}(-1)^{|R|}H(T-R)
\]
counts the same packing weights only for cycle collections covering every mark: for support \(S\) the coefficient is \(\sum_{R\subseteq M\setminus S}(-1)^{|R|}\). This gives the constructive interpretation of the repo's three-mark \(A+B+C-D-E-F+G\) correction, and explains why more local observations can fail unless the joint support is retained.

The common grammar is **compose on named interfaces, then forget**. On a disjoint ordered join one scalar happens to suffice. On a cyclic substitution the rerouting profile matters. On an overlap, names and relative placement matter until the crossing terms have been accounted for. The shared algebra supplies a link across the three counting problems without assuming that their numbers are the same objects.
