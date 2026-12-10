# An unbounded Hodge selector gap, with all minimum codes indexed by DAGs

Over \(\mathbf F_2\), for every \(k\ge1\) there is an exterior flag pattern in a Brauer chart of rank \(4k+2\) with
\[
                  |\Omega_k|=\frac{2^{8k-4}}6(256^k-64^k)
\]
flags, whose least linear reading dimension is **\(3k\)** but whose least simple-generated reading dimension is **\(4k\)**. The \(4k\)-dimensional realization is geometric by the [decomposable-selector theorem](slack_seminar_hodge_prescribed_decomposable_dual_flags_20261210.md); the smaller reading dimension is a statement about the abstract exterior code, not a collective geometric realization. The \(k=1\) pattern is the [exceptional 512 flags](slack_seminar_hodge_512_flags_force_collective_three_code.md).

Moreover the labeled minimum \(3k\)-codes are exactly acyclic directed graphs on \(k\) labeled blocks, with one of seven labels per arc. The number of nonzero simple words in a minimum code ranges in minimum and maximum from \(4\) to \(3k\) for \(k\ge2\) (three for \(k=1\)).

## 1. A product of deleted local signatures

Write \(B=A\oplus V\), where \(\dim A=2\), \(V=\bigoplus_{i=1}^k V_i\), and each \(V_i\) has four named coordinates. Let \(a,b\) be the two coordinate covectors of \(A\) extended by zero on \(V\). In block \(i\) let
\[
             U_i=\langle e_{12},e_{13},e_{14},e_{23}\rangle\subset\Lambda^2 V_i^*.
\]
Take \(\mathcal U=a\wedge b\wedge(\bigoplus_i U_i)\subset\Lambda^4B^*\), and \(\Omega_k=\operatorname{supp}\mathcal U\) on the four-planes of \(B\). Every four-plane with projection rank less than two on \(A\) is invisible. For a four-plane of full projection rank, its evaluation on \(\mathcal U\) is the evaluation of \(\bigoplus_i U_i\) on its two-plane of intersection with \(V\); this follows by taking a basis with two lifts of \(A\) and two kernel vectors.

A projected two-wedge in \(V_i\) is simple or zero. Its signature in the four coordinates of \(U_i^*\) can be **any vector except** \(\omega=(0,0,1,1)\): the Plücker relation is
\[
 x_{12}x_{34}+x_{13}x_{24}+x_{14}x_{23}=0 .
\]
If either of the first two prescribed entries is nonzero it can be solved for one of the two unprescribed entries. If both are zero the last two cannot both be one; all other cases work. In a four-space this Pfaffian condition is sufficient for a nonzero wedge to be simple. Every list of these local signatures is realizable simultaneously: choose component pairs producing the required local simple wedges, and concatenate their first and second vectors. If at least one desired signature is nonzero the resulting pair is independent. Thus the nonzero attainable signatures in \(\mathcal U^*=(\mathbf F_2^4)^k\) are exactly the nonzero members of \(\prod_i(\mathbf F_2^4\setminus\{\omega\})\).

The full exterior code shortened to \(\Omega_k\) is exactly \(\mathcal U\). First test coordinate four-planes without both \(A\) axes to rule out every coefficient not divisible by \(a\wedge b\); then test coordinate two-planes in \(V\) outside the designated positions to rule out their coefficients. Every such test lies outside \(\Omega_k\). This is also why the actual annihilator of \(\mathcal U\) is simple-generated: it is spanned by the complementary coordinate four-wedges.

For the support count, in one four-block there are \(256\) ordered vector pairs, and \(64\) give zero signature: \(46\) dependent pairs and six bases of each of the three nonzero wedges in \(\langle e_{24},e_{34}\rangle\). In \(V\) this gives \((256^k-64^k)/6\) active two-planes, since every active pair is independent. For each such two-plane \(D\), the four-planes over it with full projection onto \(A\) are graphs of maps \(A\to V/D\), with \(2^{8k-4}\) choices.

## 2. Minimum arbitrary readings and the equality codes

A code with support \(\Omega_k\) lies in \(\mathcal U\). Write \(N\) for its annihilator **inside \(\mathcal U^*\)**. It has exactly the required support iff each nonzero vector of \(N\) has a block equal to \(\omega\). For each block choose a linear form \(\ell_i\) with \(\ell_i(\omega)=1\). The map \(N\to\mathbf F_2^k\) given by the \(\ell_i\) is injective, otherwise a nonzero vector in its kernel has no block equal to \(\omega\). Thus \(\dim N\le k\), giving the \(3k\) bound; take \(N=\bigoplus_i\langle\omega\rangle\) for equality.

At equality use that isomorphism to write, for \(\theta\in\mathbf F_2^k\), the \(i\)-th block of its unique lift as
\[
                     \theta_i\omega+L_i(\theta),
           \qquad L_i:\mathbf F_2^k\longrightarrow\ker\ell_i.
\]
The support condition says that for each nonempty \(S\subseteq[k]\), some \(i\in S\) has \(L_i(\mathbf1_S)=0\). In particular \(L_i(e_i)=0\). Draw an arc \(j\to i\) with label \(L_i(e_j)\) if this is nonzero. If the graph is acyclic, every induced subgraph has a source and the condition holds. Conversely, take a shortest directed cycle if one exists. On its vertices there is no extra arc: a chord or reverse arc would give a shorter directed cycle. Every vertex therefore has exactly one nonzero incoming label on that set, contradicting the condition. This proves the exact DAG parametrization. In particular the optimal code need not be a direct sum of the \(k\) local codes.

If \(A_k\) denotes their labeled number, the seven possible nonzero labels give
\[
 A_0=1,\qquad
 A_k=\sum_{j=1}^k(-1)^{j+1}\binom{k}{j}8^{j(k-j)}A_{k-j}.
\]
This is inclusion–exclusion over a nonempty set of prescribed sources. Arcs out of the prescribed sources have eight choices (including absence), and other arcs make a smaller DAG. The first numbers are \(1,15,2689\) for \(k=1,2,3\).

## 3. Exactly what simple selectors miss

A nonzero decomposable four-form divisible by \(a\wedge b\) has a factor space containing \(a,b\): both covectors annihilate it by exterior multiplication. Modulo these two factors the remaining bivector form must be simple. On a direct sum of four-blocks, the alternating rank of a block-supported bivector is additive, so a nonzero simple form in \(\mathcal U\) lives in **one** block. Consequently a simple-generated code decomposes across the blocks. In a single block the only proper reading code with the same local flags is
\[
              \omega^\perp=\langle e_{12},e_{13},e_{14}+e_{23}\rangle.
\]
Its simple members span only \(T_i=\langle e_{12},e_{13}\rangle\), since its other four nonzero words have rank four. Testing planes in one block at a time forces the simple-generated code to be the full \(U_i\) in every block. Thus the only simple-generated code giving these flags is \(\mathcal U\), of dimension \(4k\). Its coordinate annihilator meets the hypotheses of the geometric realization theorem, so this **does** produce exactly the dimension-\(4k\) defect, not merely its flags.

For an optimal \(\mathcal U\)-subcode corresponding to the labeled DAG, its simple words in block \(i\) form the nonzero part of the space \(T_i\cap(\operatorname{im}L_i)^\perp\). If \(d_i\) is the rank of the incoming label readings restricted to \(T_i\), this contributes \(2^{2-d_i}-1\) nonzero words. A first vertex in a topological order contributes three; a second has at most one incoming label, so contributes at least one. This proves the lower bound four for \(k\ge2\). Attain it by giving the second vertex one nonzero projected label, and each later vertex one label of each independent projected type from the first two vertices. No arcs gives the upper bound \(3k\). These are exterior simple-word counts, not an assertion that every optimum is geometrically realizable or that all abstract simple words survive a generic quotient on an arbitrary surface.

The [exact replay](../../04-computation/experiments/hodge_collective_direct_sum_dag_20261210/replay.js) checks all local signatures, both first product counts and 262,209 labeled matrices through \(k=3\). The [unequal-axis localization kernel](https://github.com/eliottcassidy2000/math/commit/3c36c22a98183f81cc230ee8ee5f7041f7aaece7) prompted isolating what a local readout can miss; [S248's hierarchy](../../00-navigation/S248.md) suggested testing how one defect behaves under block assembly; the [palindromic-extremizer census](https://github.com/eliottcassidy2000/math/commit/95489cf68556b9b788eb7ff2d22e4177a701ebac) suggested counting genuinely labeled equality carriers rather than their chosen basis presentations.
