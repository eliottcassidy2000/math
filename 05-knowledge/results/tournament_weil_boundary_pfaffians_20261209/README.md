# A constructive boundary sector for the tournament Weil surface

**Result.** Two families of **squared Pfaffians**, with and without one marked boundary vertex, recover all induced Hamiltonian-path counts. The same boundary quotient has an exact positive two-point kernel before specializing away the marks. At ranks three and four, the two squared-norm deficits give the **entire** error in the square-root law. One vanishing deficit even gives an explicit, minimal switching instruction.

This is an extension of the concurrent [tournament Grassmannian and two-factor surface](../tournament_f1_correspondence_surface_20261209.md), including its warning about directly weighting Schubert cells by path counts. That note already gives the transitive Gaussian binomial, its ordinary binomial at \(q=1\), the simultaneous \(S_n\) action, a genuine componentwise curve-product intersection pairing, and a marked determinant zeta. Here the new object is the boundary-resolved positive sector, not a replacement “absolute surface.” Other inputs: [even/odd center buckets](../metagraph_even_odd_center_buckets_20261209/README.md), [formal carry characters](../arithmetic_transport_tournaments_20261209/README.md), [marked decimal phase repair](../central_words_and_decimal_holes_20261209/DIGITS.md), [Walsh sheet norms](../metagraph_walsh_sheet_forms_20261208/README.md), the [odd-cycle formula](https://arxiv.org/abs/2307.05569), and [Kedlaya's account of the geometric Weil argument](https://kskedlaya.org/weil-cohom/chapter-1.html).

## 1. A positive exterior sector that actually reads every induced subset

Let \(S=A-A^{\mathsf T}\) be the signed matrix of a tournament with ordinary adjacency \(A\), and let \(\eta=\mathbf1\). Adjoin a boundary vertex \( * \) with all old vertices beating it. More generally use a real boundary vector \(a\) and the skew extension
\[
 S[a]=\begin{pmatrix} S&a\\-a^{\mathsf T}&0\end{pmatrix}.
\]
For variables \(x_i\), write \(D=\operatorname{diag}(x_i)\), \(x_I=\prod_{i\in I}x_i\), and form
\[
 \begin{split}
 P(x)&=\sum_{|I|\ {\rm even}}\operatorname{pf}(S_I)^2x_I
      =\det(I-DS),\\
 Q_a(x)&=\sum_{|I|\ {\rm odd}}\operatorname{pf}(S[a]_{I\cup *})^2x_I .
 \end{split}
\]
The empty Pfaffian is one. The signs of the minus determinant disappear because nonzero principal minors of a skew matrix have even dimension. The positive coefficients are intrinsic exterior coordinates: for \(\omega=\sum_{i<j}S_{ij}e_i\wedge e_j\), they are the squared coordinates of \(\omega^m/m!\) and \(a\wedge\omega^m/m!\), respectively. In the two-factor construction each scalar squared coordinate can be read as the negative self-intersection of that scalar times the primitive diagonal class, divided by \(2g\), in a distinct labeled component. Orthogonality is why labels can be kept without inventing a Lorentzian path-weighted Grassmannian.

The block determinant after adjoining one mark \(y\) gives an identity in the **ordinary** polynomial/rational ring:
\[
 R_a:=Q_a/P=a^{\mathsf T}La,\qquad L=(I-DS)^{-1}D .
\]
Indeed the \(y\)-coefficient of \(\det(I-\operatorname{diag}(D,y)S[a])\) is \(P\, a^{\mathsf T}(I-DS)^{-1}Da\). Now pass to the squarefree algebra \(\mathbb Z[x_i]/(x_i^2)\). There the scaled induced-path polynomial is exactly
\[
 \boxed{\sum_{I\subseteq V}2^{|I|}H(T[I])x_I
          =\frac{P+Q_\eta}{P-Q_\eta}} .
\]
For a direct proof, \(2A=S+\eta\eta^{\mathsf T}-I\), and \(D^2=0\) gives
\[
 I-2DA=(I+D)(I-DS-D\eta\eta^{\mathsf T}).
\]
Inversion and the rank-one formula give
\[
 (I-2DA)^{-1}2D
 =2L+\frac{2(L\eta)(\eta^{\mathsf T}L)}{1-R_\eta}.
\]
Its \((i,j)\) entry counts all squarefree paths from \(i\) to \(j\), with weight \(2^{|I|}\); revisits vanish. Sum over endpoints and add the empty path to get \(1+2R_\eta/(1-R_\eta)\). Thus the two positive families really read the original marked observable and the signed, endpoint-pinned read is available if needed. Treating this as an evaluation identity for the ordinary finite path polynomial would be wrong: squarefree multiplication is essential.

**A physical formal-group law.** Under ordinal sum \(T_1\to T_2\) on disjoint labels, every induced Hamiltonian path concatenates, so the scaled path series multiply. Consequently the observed boundary fractions compose by
\[
 R_{T_1\to T_2}=\frac{R_{T_1}+R_{T_2}}{1+R_{T_1}R_{T_2}} .
\]
This identifies the earlier hyperbolic carry law with an actual positive boundary module. One portal really is needed: switching signs across a cut preserves every unbordered squared Pfaffian, but switching the middle vertex of a transitive triangle gives a cyclic triangle, changing \(H=1\) to \(H=3\). Its odd boundary coefficient changes from 1 to 9.

## 2. Positive two-point pairing with a constructive elimination

Here keep the **ordinary** variables in the right half-plane. Put \(B_x=D_x^{-1}-S\), \(L_x=B_x^{-1}\), and \(w_i(x)=(L_xa)_i/x_i\). The real part of \(B_x\) is the positive diagonal matrix with entries \(\Re(1/x_i)\), so it is invertible. The exact identity, with real \(a\), is
\[
 R_a(x)+\overline{R_a(z)}
    =\sum_i(x_i+\overline{z_i})w_i(x)\,\overline{w_i(z)} .
\]
It follows from \(L_z^*(B_z^*+B_x)L_x=L_z^*+L_x\), because skew terms cancel. In particular \(\Re R_a(x)=\sum_i\Re(x_i)|w_i(x)|^2>0\) for \(a\ne0\). For \(b=(1-R_a)/(1+R_a)\) the identity gives
\[
 1-b(x)\overline{b(z)}
   =\sum_i(x_i+\overline{z_i})k_i(x)\overline{k_i(z)},
 \qquad k_i=\sqrt2\,w_i/(1+R_a).
\]
Each coordinate kernel \(k_i(x)\overline{k_i(z)}\) is positive semidefinite on every list of probes. This is a labelled sum-of-squares **two-copy** certificate, not a positivity assertion about a compressed Hamiltonian weight.

The same calculation gives a move: eliminate any nonempty interior block by Schur complement. If \(C\) is the boundary Schur complement of \(B\), embed \(v\) as \(u=(v,-B_{\rm int,int}^{-1}B_{\rm int,bdry}v)\). Then \(v^*Cv=u^*Bu\), so the effective operator has positive real part; its inverse computes the boundary block of \(B^{-1}\) exactly. Repeat as needed. This gives a constructive local transport that never assumes positiveness of a discarded boundary sector. As in [McCormick's comparison paper](https://arxiv.org/abs/2612.12750), the distinction is between a bulk estimate, a boundary response and an equality case. The identity here is finite linear algebra, not a curvature or renormalised-volume theorem.

## 3. Two low-degree nonnegative defects give the whole norm error

Let \(n=2r+1\), \(G=S^{\mathsf T}S\), \(J=\eta\eta^{\mathsf T}\). With unscaled \(P,Q\) as above define
\[
 d_4=\binom r2 n^2-\sum_{|I|=4}\operatorname{pf}(S_I)^2,\qquad
 d_3^\partial=n\binom n2-\sum_{|I|=3}\operatorname{pf}(S[\eta]_{I\cup *})^2 .
\]
Then
\[
 \boxed{\|G-(nI-J)\|_{\rm F}^2=4d_4+2d_3^\partial,\qquad
 d_4\ge0,\quad d_3^\partial\ge0.}
\]
For proof choose the \(r\) skew singular values \(\sigma_i\ge0\), one per two-dimensional block, padding with zeros if needed. \(\sum \sigma_i^2=rn\) because each off-diagonal entry has magnitude one. The unbordered fourth-degree sum is \(\sum_{i<j}\sigma_i^2\sigma_j^2\), by the orthogonal block form of \(\omega\). Thus \(d_4=\frac12\sum(\sigma_i^2-n)^2\). For the second, \(\|a\wedge\omega\|^2=\|a\|^2\|\omega\|^2-\|\iota_a\omega\|^2\), as one sees putting \(a\) on a coordinate axis. At \(a=\eta\) the contraction is \(S\eta\) up to sign, so \(d_3^\partial=\|S\eta\|^2\). Now \(\operatorname{Tr}(G^2)-n^2(n-1)=4d_4\). Expanding the target squared error contributes the remaining \(2\eta^{\mathsf T}G\eta=2d_3^\partial\). On the centered subspace the skew operator \(F=(I-J/n)S(I-J/n)\) therefore has squared-singular-value error at most \(\sqrt{4d_4+2d_3^\partial}+d_3^\partial/n\) in operator norm: compress \(G\) and subtract the omitted rank-one term with norm \(d_3^\partial/n\).

The two defects have distinct rigidity. Both zero iff the tournament is doubly regular. But **\(d_4=0\) alone is already a constructive statement**: \(G=nI-ss^{\mathsf T}\) with \(s_i=\pm1\) (the Gram diagonal fixes the magnitudes of its kernel vector). Set \(s_1=1\), then read \(s_j=-G_{1j}\) for \(j>1\). Switching the vertices with \(s_j=-1\) conjugates by \(\operatorname{diag}(s)\) and produces a doubly regular tournament. This is the only such orientation in the switching orbit on the fixed labels. Flipping the cut explicitly uses exactly \(k(n-k)\) single arcs, \(k=\#\{s_j=-1\}\); there is no shorter route of single arc flips to this particular endpoint, and \(\min(k,n-k)\) vertex switches suffice. There is no search for a correcting cut. The cyclic five-tournament has defects \((20,0)\); a one-vertex switch of the Paley seven-tournament has \((0,24)\). The primitive and boundary tests are independent. [The quartic arithmetic test](QUARTIC.md) additionally gives the sharp universal floor for regular orders \(1\bmod 4\), attained by a literal phase tournament at primes \(a^2+4\). The formula diagnoses the finite square-root norm gap rather than assuming a degree-normalized adjoint relation.

## 4. Decode a board from positive marks plus exactly one sign

There is also a literal “verification tells you the move” theorem without assuming \(d_4=0\). For three distinct labels \(i,k,j\), read the \(\{i,k,j\}\) coefficient in \(Q_{e_i+e_j}\). Expanding its four-by-four Pfaffian, this coefficient is
\[
 2+2 S_{ik} S_{kj}\ \in\{0,4\}.
\]
It tells the relative sign of two incident arcs even though the read itself is a nonnegative square. Put one vertex for each **unordered** comparison and join comparisons that share a site: this is the line graph of \(K_n\). Both signs can be put in a fixed increasing-label convention with a known minus at a reversed reading. Take a spanning tree in this line graph, ask the probe on each tree edge, and read the absolute direction of the root comparison once. Propagation gives every literal arc. For example root at \(\{0,1\}\); attach other \(\{0,j\}\) to that root, and each \(\{i,j\}\) with neither index zero to \(\{0,i\}\). With \(m=\binom n2\) this uses \(m-1\) two-valued positive reads and one sign, optimal for this repertoire since there are \(2^m\) labeled boards. All squared portal reads are unchanged by full converse, so some non-square bit really is necessary. Given a source and target board, compare the decoded bits and flip exactly the differing arcs. That is an optimal single-arc route, not a claim about resolving an arbitrary compressed inverse problem.

In particular a positivity certificate, a bounded search space and an effective move rule are genuinely different. The linked [unit-distance project](https://github.com/elliotglazer/hadwiger-nelson-tree3/) explicitly separates its paper size argument, a checked extraction implication, and its open end-to-end proof-term gate. The cube story suggests asking for the move rule separately; compactness of an encoding or existence of a finite witness does not supply a polynomial-time SAT algorithm. Neither this tournament model nor those analogies identify an absolute arithmetic surface, prove RH, or prove \(P=NP\).

A compactness control makes the distinction sharp. On \(K=\{0\}\cup\{1/n:n\ge1\}\), let the continuous move send \(1/n\mapsto1/(n-1)\) for \(n>1\), and \(1\mapsto0,\ 0\mapsto0\). Every point reaches the solved point 0, but the required numbers of moves are unbounded. Compactness would give a uniform bound if the preimages of a **solved open region** covered the space; it still would not give an efficient way to identify the member of the subcover for a succinct input. In the tournament decoder the actual finite list of probes, not compactness, gives the algorithm.

[Exact replay](replay.cjs) checks the squared-sector path identity by subset dynamic programming, the defect on every tournament of orders three and five, exact switching at order seven, rational two-point probes, and the literal orientation decoder.
