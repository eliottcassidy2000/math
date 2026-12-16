# Exterior spectral transfer for the shortest +7 Moore-57 mode

The [radius-two equality at eigenvalue +7](https://github.com/eliottcassidy2000/math/blob/1110e77cb8dfbe5177868c5eb2ac114fe8025550/research/fermat-moore57-cut-energy-gap-and-single-star-defect.md) would give two anticomplete induced Hoffman–Singleton graphs \(S_+\) and \(S_-\). Contrast the [fully forced anti-flag spectrum at eigenvalue −8](https://github.com/eliottcassidy2000/math/blob/71579a1d65d8666d616f0c0f81f63546d520b7ce/research/moore57-projective-plane-antiflag-induced-spectrum.md): in the +7 case the two exterior spectra are not independently specified, but one determines the other exactly. Every component of the smaller exterior graph has size divisible by 50.

Let \(S=S_+\cup S_-\). Every vertex outside meets at most one vertex of each half, since either half already supplies all distance-two contacts between its vertices. Every plus–minus pair has its unique common neighbor outside; the 2,500 distinct such neighbors exhaust boundary incidence on both sides. Let T denote these labelled pair vertices, and U the 650 vertices missing S. With s,t their S,T indicators, \(As=7s+2t\) and \(A^2=56I-A+J\) give \(At=50\mathbf1-8t\). Thus the induced T graph is 42-regular, the induced U graph is 7-regular, each U vertex has 50 T neighbors, and each T vertex has 13 U neighbors.

Let the adjacency blocks be \(P=A[S]\), \(D=A[T]\), \(W=A[U]\), \(C=A[S,T]\), and \(F=A[T,U]\). The squared-adjacency identity gives
\[
CF=J,\quad DC^{\mathsf T}=J-C^{\mathsf T}(I+P),\quad
DF=J-F(I+W),\quad F^{\mathsf T}F=56I-W-W^2+J,
\]
\[
D^2+D=56I+J-C^{\mathsf T}C-FF^{\mathsf T}.
\]
The labels make \(CC^{\mathsf T}=50I+A(K_{50,50})\). Thus \(C^{\mathsf T}\) kills the difference of the two half constants, and transfers the remaining centred S modes to T. Each Hoffman–Singleton half has 28 copies of 2 and 21 of −3 off its constant line, so this transfer contributes \(-3^{(56)}\) and \(2^{(42)}\), meaning 56 copies of −3 and 42 copies of 2.

On the centred U-space the image by F transfers \(\lambda\) to \(-1-\lambda\), unless \(\lambda=7\), which \(F^{\mathsf T}F=(7I-W)(8I+W)\) kills there. There is no eigenvalue −8 in the 7-regular U graph. Its centred image is orthogonal to the centred S image by \(CF=J\). If U has c components, the transfer from U has rank \(650-c\). The remaining T space, after removing also the constants and the S transfer, has dimension \(1751+c\). Its eigenvalues are 7 and −8 by the last identity. Trace zero forces multiplicities 980 and \(771+c\). Equivalently, **irrespective of c**, the multiset spectrum of T is
\[
\{42\}\ \cup\ \{-3^{(56)},2^{(42)},7^{(980)},(-8)^{(772)}\}
\ \cup\ \{-1-\lambda:\lambda\in\operatorname{Spec}(W)\text{ with one constant 7 deleted}\}.
\]
Indeed the extra \(c-1\) copies of 7 on U would reinsert \(c-1\) copies of −8 on T, exactly balancing the change in the free-space count.

For a component \(U_i\), its indicator minus \(|U_i|/650\) times the U constant is centred and has eigenvalue 7. It is killed by F, so **every** vertex of T has \(13|U_i|/650=|U_i|/50\) neighbors in \(U_i\). This gives the divisibility claim. A size-50 component, if one occurs, is itself Hoffman–Singleton by degree seven and the girth-five Moore count.

Let \(c_j(V)\) count unoriented simple j-cycles wholly within the induced graph on V. The spectral transfer gives
\[
c_5(T)+c_5(U)=12,154,380,\qquad
c_6(T)-c_6(U)-5c_5(U)=409,043,600.
\]
For integer replay, \(\operatorname{tr}W^j=(650,0,4550,0,59150)\) for \(j=0,\ldots,4\). Expand \(\operatorname{tr}(-I-W)^5\) and \(\operatorname{tr}(-I-W)^6\) and subtract the one constant contribution \((-8)^j\). For either exterior graph, trace five is ten times its pentagon count. At length six subtract \(v r(5r^2-6r+2)\) tree-like returns for v vertices and common degree r, then divide by twelve. The tree return counts to subtract are 932750 at U and 899850000 at T. This is conditional on the shortest +7 mode and the parent graph, not a claim of either's existence.
