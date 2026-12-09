# Binary Gram completion, signed Ramanujan modes, and the true dilation norm

2026-12-09. **PROVED:** exact binary three-row Gram feasibility, a strict pairwise/negative triple at square width four, a signed Ramanujan kernel with different local and global repair thresholds, and the exact norm of finite Möbius dilations in the critical weighted space. **FINITE-EXACT:** two six-vertex tournaments with the same labelled signed Gram have different Hamiltonian counts. The norm obstruction concerns all input functions, not cancellation on one particular prime observable.

Inheritance: [the two-tournament square codec](binary_clock_paley_mahler_20261207/README.md), [framed Hadamard tilings](third_cover_binary_tilings_20261117/README.md), [real coalescence and torsion Grams](collatz_coalescence_occupancy_ogg_torsion_fifteen_20261209.md), [THM-873: the Ramanujan Fourier packets](../../01-canon/theorems/THM-873-ramanujan-fourier-expansion-of-interval-core-good-sets.md), [the Ramanujan/marked degree-57 window](moore57_ramanujan_marked_window_20261201/README.md), and the [nonlinear prime-gap alternative](rh_24_25_correction_and_prime_gap_debt_20261209/README.md). The two exact obstructions below are missing **joint feasibility** in the binary tile and missing **coherent phase** in the analytic norm.

## 1. A binary square is two marked tilings, but its Gram requires all rows to coexist

The ordinary square codec reads the strict upper and lower triangle as two independent tournament comparison sets, sends the diagonal to the marked spokes of the larger tournament, and uses \(\binom n2+\binom{n+1}2=n^2\). It preserves coordinates in that frame, not arbitrary relabelings. A genuine binary-square row Gram \(BB^\top\) is always PSD. The failure occurs when one assembles individually plausible overlaps without a single common \(B\).

For three binary rows, let \(a,b,c\) be their sizes and \(p,q,r\) the overlaps for pairs \(12,13,23\). For \(n\) common columns the exact feasibility test, if there are no prescribed individual columns, is an **integer** in the interval
\[
 \max(0,p+q-a,p+r-b,q+r-c)
 \ \le t\le\
 \min(p,q,r,n-a-b-c+p+q+r).
\]
Here \(t\) is the triple overlap. Inclusion–exclusion supplies all eight Boolean atoms, so nonnegativity of those eight numbers proves necessity and sufficiency. This explicitly names what separate pairwise checks never agree on. A Gram PSD test is itself weaker than exact binary realization.

A smallest-host strict pairwise obstruction is the proposed Gram
\[
 G=\begin{pmatrix}1&1&0\\1&2&2\\0&2&3\end{pmatrix}.
\]
Each pair is possible even **in a reflexive \(4\times4\) binary matrix** on the same named sites if considered separately. For rows \(1,2\) take supports \(\{1\},\{1,2\}\); for \(1,3\) take \(\{1\},\{2,3,4\}\); for \(2,3\) take \(\{2,3\},\{2,3,4\}\); fill other rows by their singleton diagonals. The two-by-two principal minors are \(1,3,2\), all strict; but the determinant is \(-1\). In a common realization row 1 would be contained in row 2, row 2 in row 3, and row 1 disjoint from row 3. No choice of diagonal convention repairs this. The interval test gives \(t\ge1\) and \(t\le0\). For at most three common columns, a full-size row is the entire host and cannot introduce a PSD obstruction once the other pair is feasible. If all rows have size at most two, strict pairs of two size-two rows must intersect in one point (when feasible); pairs with a singleton intersect in zero or one, and distinct strict singleton pairs in zero. Substitution for the four sorted size types \(111,112,122,222\) gives nonnegative determinants. Thus four columns are indeed necessary for this kind of negative determinant. Conversely one can have strict PSD and still fail binary feasibility, even with no width limit: sizes \(4,4,4\), overlaps \(3,3,1\) have determinant 6, while the interval requires \(t\ge2\) and \(t\le1\).

**Gluing the Gram does not recover the tournament.** For the genuine tournament adjacency \(A\), \(A+A^\top=J-I\), and
\[
 AA^\top-A^\top A=AJ-JA
  =d\mathbf1^\top+\mathbf1 d^\top-(n-1)J
\]
for the out-degree vector \(d\). Thus the centered row and column Grams are the same for an actual tournament. This is a constraint tying the two independent binary halves; two unrelated tilings are not entitled to it. The signed Seidel matrix \(S=A-A^\top\) has Gram \(-S^2\). Even that full labelled Gram can lose Hamiltonian information: with labels \(0,\ldots,5\), adjacency bit rows
\[
 (42,8,3,4,15,30),\qquad (52,21,0,7,12,30)
\]
give identical \(SS^\top\) but Hamiltonian path counts 17 and 13. Literal enumeration gives end-count rows \((1,6,3,5,1,1)\), \((0,0,13,0,0,0)\). For a short Gram certificate, it is block diagonal on the groups \((0,1,3),(2,4,5)\); in these orders both blocks are \(\left(\begin{smallmatrix}5&2&-2\\2&5&2\\-2&2&5\end{smallmatrix}\right)\). Binary encoding retains the original directions; squaring a skew orientation does not.

A repair when extra rooted witnesses are available: from \(G=-S^2\) and the checked vectors \(Sx_\ell\), on each positive eigenspace \(E\) the projected pairs satisfy \(S\,\pi_E x_\ell=\pi_E Sx_\ell\) and \(S\,\pi_E Sx_\ell=-\lambda_E\pi_E x_\ell\). If those pairs span every such \(E\), the marked observations determine \(S\) exactly (on the zero eigenspace it vanishes). Thus there is an exact condition on the missing observers, not just a demand to collect more pairwise data.

## 2. A Ramanujan-negative mode hidden from every pair

Use the [ordinary Ramanujan sum](https://dlmf.nist.gov/27.10) \(c_d(t)=\sum_{(a,d)=1} e^{2\pi i at/d}\). For \(d\mid m\), the circulant \(c_d(x-y)/m\) is the orthogonal projector on the primitive characters of exact order \(d\) in \(\mathbb Z/m\mathbb Z\). Different orders give orthogonal projectors. Thus the signed mixture \(\sum_{d\mid m}w_d c_d(x-y)\) is PSD on the whole group iff all \(w_d\ge0\). This is the same marked-period mechanism used in the older Ramanujan Fourier analysis, but positivity now depends on the sign in **every** mode, not on the signs of cells or pairwise minors.

A concrete nonnegative-entry counterexample is
\[
 K(t)=5c_1(t)-c_2(t)+2c_4(t),\qquad t\in\mathbb Z/4.
\]
Its cyclic row is \((8,6,0,6)\), so every two-site principal minor is 28 or 64, both strict. The restriction to \(0,1,2\) has determinant \(-64\). These pair data are also realizable individually as integer binary overlaps of two size-eight rows on a host of at least sixteen columns. Its neglected full-board mode is the parity character, of eigenvalue \(-4\).

There is a quantitative repair boundary. Add \(\tau c_2(t)\), \(\tau\ge0\). Then the three-point determinant is \(-64+384\tau\), by the rank-one determinant formula for \((1,-1,1)(1,-1,1)^\top\). The two-point minors remain strictly positive, and all triples are translates. Thus **every triple is positive definite for \(\tau>1/6\)**, but the full board is PSD only when \(\tau\ge1\): the bad eigenvalue is \(4(\tau-1)\). More generally, for even \(m\), \(\sum_{d\mid m}c_d=m\delta_0\). Subtracting \(a\,c_2\) gives \(m I-a vv^\top\) with \(v_x=(-1)^x\), so every restriction to \(k\) distinct sites is positive definite for \(a<m/k\), while the whole board is PSD iff \(a\le1\) (for \(a\ge0\)). Choose \(m/(k+1)<a<m/k\) to separate every \(k\)-test from the \((k+1)\)-test. No explanation purely by pairwise stamps can see this negative mode.

## 3. The prime dilation: the nominal exponent and operator exponent must be combined

Use the convention \(D_n f(x)=f(x/n)\). On \(H_s=L^2((0,\infty), x^{2s-1}dx)\),
\[
 \|D_n f\|_{H_s}=n^s\|f\|_{H_s}.
\]
Thus on \(x^{18}dx\) the stated \(n^{19/2}\) is the **exact** norm, and the coefficient \(n^{-10}\) leaves \(n^{-1/2}\), not a tenth-power tail. For the opposite dilation convention the norm is inverted; recording the measure and direction is essential. The natural log-prime instance is the exact root inversion \(\theta(e^t)=\sum_{n\ge1}\mu(n)\psi(e^{t/n})\), pointwise finite as \(\psi(e^u)=0\) for \(0<u<\log2\). Defining \(f(t)=t^{-10}\psi(e^t)\) gives \(t^{-10}\theta(e^t)=\sum_n\mu(n)n^{-10}D_nf(t)\). This algebraic identity is not an assertion that the unsmoothed prime functions lie in the infinite weighted space; any centering must be applied consistently to the inverse identity.

The finite weighted operator norm is sharper than merely summing individual bounds. Set \(U_sf(t)=e^{st}f(e^t)\), a unitary map onto \(L^2(\mathbb R)\). It takes \(n^{-10}D_n\) to \(n^{-(10-s)}\) times translation by \(\log n\), with sign convention \(g(t)\mapsto g(t-\log n)\). In particular for any finite set \(E\),
\[
 \boxed{\left\|\sum_{n\in E}\mu(n)n^{-10}D_n\right\|_{H_s}
  =\sum_{n\in E}|\mu(n)|n^{-(10-s)}.}
\]
The Fourier multiplier is \(\sum_{n\in E}\mu(n)n^{-(10-s)}e^{-i\xi\log n}\). The triangle bound is sharp: the logarithms of the finitely many primes dividing the squarefree \(n\in E\) have no nonzero integer relation, by unique factorization. Their simultaneous phases can approach \(-1\) by [Kronecker approximation](https://doi.org/10.1016/j.indag.2016.02.002). On squarefree \(n\) this cancels the Möbius sign in every term at once. For nonnegative prime weights the same norm equality holds directly at frequency zero. With a zero extension from \([1,\infty)\) the same finite norm holds: upper bound by the norm on the whole line, and lower bound by arbitrarily long modulated packets supported entirely in positive \(t\).

The Gram form explains why discarding cross-terms is not safe. A normalized packet \(L^{-1/2}\mathbf1_{[0,L]}(t)e^{i\xi t}\) has translate Gram entries of modulus \((1-|\log(n/m)|/L)_+\), with phase \(e^{i\xi(\log m-\log n)}\) (inner product linear in the second variable). For a finite family this tends to a rank-one phase matrix as \(L\to\infty\). The same choice of \(\xi\) aligns the Möbius signs with that matrix. A diagonal-only estimate, or independent pairwise error budgets, misses exactly those coherent inputs.

At \(s=19/2\), taking \(E=[1,N]\) gives
\[
 \frac{12}{\pi^2}\sqrt N+O(\log N),
\]
by \(\sum_{n\le X}|\mu(n)|=6X/\pi^2+O(\sqrt X)\) and partial summation. For a positive prime row the unweighted prime norm is \(\sim 2\sqrt N/\log N\), and a \(\log p\)-weighted row has norm \(\sim2\sqrt N\). For the Möbius series the exact norm-summability boundary is \(s<9\): at \(s=9\) it grows as \((6/\pi^2)\log N+O(1)\), and at larger \(s\) the norms are unbounded. In the convergent region the symbol is \(1/\zeta(10-s+i\xi)\). At the stated \(s=19/2\), the divergence of partial norms precludes strong convergence on **every** \(H_s\) input by uniform boundedness, regardless of RH. It does not preclude exploiting the specific prime vector or a restricted spectral or height window. For example, compress both sides to one bounded log-coordinate interval of length \(L\), and all shifts with \(\log n>L\) vanish identically. That is a sound finite-height remedy, not a proof of a uniform critical-line bound.

The two lessons are exact parallels: the real Gram of a legal binary square is global, and the true dilation Gram includes coherent phases. Pairwise-looking quantities or nominal decay powers certify neither of those joint objects.
