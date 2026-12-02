# Németh–Seberry–Shu: the first square-overlap channel beyond Fourier magnitudes

The [linked Németh–Seberry–Shu proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/nemeth-seberry-shu/PROOF.md) uses a rook expansion whose leading pairing terms are determined by Fourier magnitudes. The result below looks one layer deeper. For infinitely many prime orders there are near-full binary circulants with **the same Fourier magnitudes at every marked frequency** and distinct permanents. The first difference is at rook degree seven, where two squares share a contact. For prime circulant tournaments, in contrast, even a single extremal nontrivial singular value determines the tournament up to isomorphism.

This uses the same distinction as the repo's [permanental companion](../../../01-canon/theorems/THM-506-permanental-companion.md) and [Wick-channel decoder](../../../01-canon/theorems/THM-2631-homogeneous-wick-channel-linear-decoder-and-private-row-no-go.md): the leading summary can erase overlap information. The conclusion is not that distinct permanent values give distinct Hamiltonian path totals.

## 1. Seven rooks detect the shared edge of two squares

For a binary circulant biadjacency matrix C on p rows and columns with support S, let
\[
 d(a)=|S\cap(S+a)|.
\]
The two common-neighbor matrices \(CC^{\mathsf T},C^{\mathsf T}C\) both have this difference profile (d is even). Its Fourier transform is the squared modulus of the support transform. Write \(r_j(C)\) for the number of j-edge matchings in the bipartite graph.

**Lemma.** If two such matrices C,D have identical d at every difference, then \(r_j(C)=r_j(D)\) for \(j\le6\). Write \(W=CC^{\mathsf T}C\) and
\[
 L(C)=\sum_{i,j:C_{ij}=1}W_{ij}^2 .
\]
Then \(r_7(C)-r_7(D)=2(L(C)-L(D))\).

**Proof.** Label the j chosen edges. Enforce injectivity separately on their row and column labels by Möbius inversion on the two partition lattices, and divide by j!. A block of size a has weight \((-1)^{a-1}(a-1)!\). Each resulting term is an unrestricted shore-preserving homomorphism count of a bipartite multigraph. Parallel edges collapse because the entries are Boolean. Removing a leaf multiplies the count by k, the common row degree; removing an isolated vertex multiplies it by p. The remaining simple core has minimum degree two. With at most six edges the only nonempty possible cores are the 4-cycle, the 6-cycle, and \(K_{2,3}\) in either shore orientation. The cycle counts are traces of powers of \(CC^{\mathsf T}\), and the complete bipartite counts are sums of cubes of common-neighbor numbers. Hence all are determined by d.

With seven edges there is just one extra possible simple core: a 6-cycle plus a chord, i.e. two squares sharing an edge. To see this, a connected seven-edge core has at most seven vertices. Seven vertices would all have degree two, which is impossible for an odd cycle in a bipartite graph. Six vertices must split 3+3, since with only two vertices on one shore the other four would require at least eight edges. The 3+3 board is \(K_{3,3}\) minus a matching of size two. A disconnected core requires at least eight edges. For the seven-edge core no edge was collapsed or removed. Its degree patterns on both shores are (3,2,2), giving Möbius weight 2 per shore. There are \(7!/2\) labelled edge structures since the only nonidentity shore-preserving automorphism exchanges the two squares. Its coefficient is therefore \(4(7!/2)/7!=2\). Its homomorphism count is L: choose the common edge, then independently choose the two length-three return routes. This proves the lemma.

For a marked edge write \(q_{ij}\) for the number of simple squares through it. Then \(W_{ij}=2k-1+q_{ij}\): the nonsimple routes have an intermediate row equal to the original row or an intermediate column equal to the original column, with one route counted twice. The sum of the q's is four times the square count and is fixed by d. Thus the new term measures the **second moment of square occupancy across contacts**. In a square-free Moore-style contact board all q's are zero. It is not merely a count of how many squares occur; it records whether those squares reuse the same contact.

This threshold is unchanged by centering. For scalar \(\alpha,\beta\), expanding rook products gives
\[
 r_m(\alpha C+\beta J)=
 \sum_{j\le m}r_j(C)\alpha^j\beta^{m-j}{p-j\choose m-j}^2(m-j)! ,
\]
where J is the all-ones matrix. At degree seven the difference is therefore multiplied by \(\alpha^7\). This connects the exact threshold to the centered rook expansion in the linked proof.

## 2. A finite witness and a family valid at every large prime

At p=13 take \(S=\{0,3,4,5,6,9\}\) and \(T=\{0,1,2,4,5,8\}\). Their autocorrelations agree. On the six marked edges from any row, the respective W lists are \((19,19,19,19,19,19)\) and \((18,20,18,20,20,18)\), up to ordering. Therefore the seven-rook difference is \(-156\). Exact subset DP gives permanents **471750 and 474558**.

For an infinite family, take \(U=\{0,6,7\}\), \(V=\{0,3,5\}\) and
\[
 S=U+V,\qquad T=U-V+5 .
\]
Both sums are collision-free, with nine entries in [0,12]. Their Laurent masks satisfy \(f_S f_S^*=f_T f_T^*\), by multiplying the two factors and their reversals; hence the autocorrelations agree modulo every \(p>24\). Also \(W_{0,a}=\sum_{b\in S}d(a-b)\) for a marked edge \(a\in S\), and likewise for T, so the following per-row numbers remain unchanged for all \(p>24\):
\[
 L(C_p(S))/p=14659,\qquad L(C_p(T))/p=14681 .
\]
Consequently \(r_7(C_p(S))-r_7(C_p(T))=-44p\).

## 3. The actual binary permanents differ at every sufficiently large prime

Let \(J\) be all ones and \(C_S=C_p(S)\), \(C_T=C_p(T)\) from §2. We prove
\[
 \frac{\operatorname{per}(J-C_S)-\operatorname{per}(J-C_T)}{p!}
       =44e^{-9}p^{-6}+O(p^{-7}).
\]
Thus even the *entire marked Fourier magnitude vector* does not recover these permanent values. The two binary complements have row sum \(p-9\) and still have equal Fourier magnitudes at every frequency.

Here are the analytic details, including control of the terms beyond seven. For a board with bounded row and column degree k use its rook polynomial \(R(z)=\sum_m r_m z^m\). It is the independence polynomial of the line graph of the board, whose maximum degree is at most \(\Delta=2(k-1)\). In a fixed disk \(|z|\le 2^{-\Delta-1}\) this polynomial is zero-free, with an analytic logarithm bounded in modulus by a constant times the number of edges. Indeed, vertex deletion gives \(I_G=I_{G-v}+zI_{G-N[v]}\). Induct on the graph to bound \(|I_G/I_{G-v}-1|\le1/2\): the quotient \(I_{G-N[v]}/I_{G-v}\) is a product of at most \(\Delta\) inverses of preceding deletion ratios, each of modulus at most 2. The ratio is \(1+w\), \(|w|\le 1/2\), and its principal log has modulus at most \(\log 2\) by the power series. Telescoping over deletion proves the bound for \(\log R\). By Cauchy's estimate, its j-th coefficient is \(O_k(p C_k^j)\) for a constant \(C_k\).

The first differing log coefficient is still the seventh, because lower rook coefficients agree. At \(z=-1/x\) with \(p/2\le x\le2p\), uniformly,
\[
 \log R_S(z)-\log R_T(z)=-44p z^7+O(p^{-7}),\qquad
 \log R_T(z)=-9p/x+O(p^{-1}).
\]
Exponentiation yields \(R_S(-1/x)-R_T(-1/x)=44p\,x^{-7}e^{-9p/x}+O(p^{-7})\).

To recover the permanent, take \(X\sim\mathrm{Gamma}(p+1,1)\). Inclusion–exclusion gives \(\operatorname{per}(J-C)/p!=\mathbf E R(-1/X)\), since \(\mathbf E X^{-m}=(p-m)!/p!\) for \(0\le m\le p\). Outside \([p/2,2p]\), the expectation of the absolute coefficient series is exponentially small. In fact \(r_m\le {p\choose m} k^m\), and multiplying the gamma density by \(X^{-m}\) and renormalizing changes the shape to \(p+1-m\). For \(m\le p/4\) both tails are exponentially small uniformly by the gamma Chernoff bound (its mgf is \((1-t)^{-(p+1-m)}\)); the coefficient prefactors sum to at most \(\sum k^m/m!=e^k\). For \(m>p/4\) the bound \(k^m/m!\) alone gives an exponentially small sum. Finally \(f(u)=u^{-7}e^{-9/u}\) has bounded first two derivatives on \([1/2,2]\), and \(\mathbf E(X/p-1)=1/p,\ \mathbf E(X/p-1)^2=O(1/p)\). Taylor expansion on the middle interval gives \(\mathbf E[f(X/p)\mathbf1_{\{p/2\le X\le2p\}}]=e^{-9}+O(1/p)\). This proves the displayed asymptotic. It neither improves the linked quadratic lower bound on the *number* of values nor settles the fixed-sparse-row conjecture.

## 4. Prime circulant tournaments do not have this ambiguity

Take prime p and a tournament support S, choosing exactly one of a and −a for each nonzero pair. Its nontrivial Fourier eigenvalues \(\lambda_\ell=\sum_{s\in S}\zeta^{\ell s}\) satisfy \(\lambda_\ell+\overline{\lambda_\ell}=-1\). Thus a nontrivial singular value determines its complex eigenvalue up to conjugation. If two such tournaments have the same largest nontrivial singular value, choose frequencies \(\ell,m\ne0\) giving this common value. After negating one frequency if needed, equality of the eigenvalues gives
\[
 \sum_{s\in S}\zeta^{\ell s}=\sum_{t\in T}\zeta^{mt}.
\]
The difference polynomial of these two masks has degree at most \(p-1\), zero constant term, and vanishes at \(\zeta\). It is a multiple of the prime cyclotomic polynomial \(1+X+\cdots+X^{p-1}\), hence is zero. So \(\ell S=mT\), i.e. a multiplier relabels one tournament as the other. This includes p=3 (where there is only one class). The row-sum eigenvalue is excluded when taking the nontrivial maximum; for p≥5 it is also the unique largest singular value, by the strict triangle inequality on a support with at least two elements.

In particular, the nontrivial singular maximum takes exactly
\[
 \frac1{p-1}\sum_{\substack{d\mid p-1\\d\ {\rm odd}}}
       \varphi(d)\, 2^{(p-1)/(2d)}
\]
distinct values in the tournament slice. Burnside counts multiplier orbits: even-order multipliers have a power acting by reversal and fix no skew support; odd-order multipliers with order d have paired orbits of size d, allowing one independent choice per pair. A general tournament isomorphism preserves singular values, so the multiplier orbits really are the isomorphism classes within this prime circulant family. This is a classification of the spectral profiles, **not** a lower bound on distinct Hamiltonian totals or permanent values.

The contrast with §3 is concrete. On ordinary binary boards the paired Fourier quantities forget square reuse; on a prime circulant tournament the complement relation fixes the real part of each mode and ties the remaining sign back to a multiplier. A promising next question is whether a *short* phase-sensitive statistic, weaker than a full singular value, already separates useful families in the earlier [circulant Hamiltonian-excess program](../../hypotheses/HYP-9028-circulant-hamiltonian-excess-tends-to-e.md). The seven-rook statistic is a candidate, not a claimed Hamiltonian selector.

Run `node replay.js` for exact finite certificates.
