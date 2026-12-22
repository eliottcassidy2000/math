# Spectral atoms of tight graph operators: general realization of fractional cuts and sharp entropy nonidentification
2026-12-22. Extends Riemann's necessary fractional atom-cut description and Hardy's scalar-atom Walsh-sheet converse. Context: [Mészáros, Limiting entropy of determinantal processes](https://arxiv.org/pdf/1905.11459), local graph-operator framework and tightness; [Heraclitus's independent tight-calculus audit](https://github.com/eliottcassidy2000/math/blob/4ff48c6e72184635dba13a6b6ca2b8c9731b2d99/research/heraclitus-dpp-meszaros-tightness-second-moment-joint-calculus-and-projection-lift.md). These are new elementary constructions around the singular-cut boundary; not a claim of priority, entropy theorem for nontight cuts, or an Erdős #600 proof.

## A. Full spectral-atom interval is attainable on the entire marked operator bank
Assume a jointly locally convergent bank of positive contractions (T_n,B_n), with T_n asymptotically tight, on connected finite bounded-degree graphs G_n with |V_n|→∞, limiting (T,B), and 0<=B<=E={1_c(T)} for a specified c∈(0,1). Here E denotes the actual spectral projection, not scalar atom mass. Other named tight contractions can be retained jointly. Then there is a sequence of connected finite bounded-degree graphs made of remote copies of G_n and positive contractions T'_n converging tightly to T with the SAME local marked bank, such that the sharp closed cut P'_n=1_[c,1](T'_n) converges jointly locally to
```
P = 1_(c,1](T)+B.
```
The limiting missing squared-row mass is exactly E_o tr_o(B−B²). Thus the necessary interval from the atom-cut theorem is also sufficient whenever the marked pair T,B admits a common finite approximation with T_n tight, not only in the scalar atom case.

Proof: choose δ_n→0 sufficiently slowly. At each fixed δ>0 choose both endpoints c±δ outside the mean spectral atoms; the non-atom cutoff lemma gives local and tight convergence of the interval projection E_n=1_[c−δ_n,c+δ_n](T_n) and upper complement A_n=1_(c+δ_n,1](T_n) to E and A=1_(c,1](T), by a diagonal argument as δ→0. As independently emphasized by Heraclitus, no tightness premise on B_n is required: since E_n is tight, the normalized trace of B_n(I−E_n) tends to the trace of B(I−E)=0 by truncating the one product with the tight factor. Positivity gives ||B_n(I−E_n)||_2,n²<=tr_n B_n(I−E_n). Hence C_n=E_n B_n E_n differs from B_n by o(1) normalized Hilbert–Schmidt, and converges jointly locally to B (reverse ball multiplicity is bounded for every fixed radius). C_n is a positive contraction on E_n, and is tight if B_n was tight. Tightness of A_n,E_n follows because limiting projections are actual projections and their traces converge.

Take M_n=2^k growing copies, join successive copies by one sparse bridge each. Uniform root leaves any fixed-radius bridge neighborhood with probability tending to one, since degree bound fixed and |V_n|→∞. Put on those sheets the exact projection
```
Q_n=(H_M⊗I) diag(1_[i/M,1](C_n):i=1,...,M) (H_M^T⊗I),
```
H_M real normalized Walsh-Hadamard. Every same-sheet block equals C_hat=floor(M C_n)/M, within 1/M of C_n in operator norm. Q_n is supported on I_M⊗E_n because each threshold is positive. Define
```
T'_n= I_M⊗[(I−E_n)T_n+cE_n] + ε_n(2Q_n−I_M⊗E_n)
```
with 0<ε_n<min(c,1−c) and ε_n→0. It is a positive contraction and is within δ_n+ε_n in operator norm of I_M⊗T_n. Thus it converges locally and tightly to T; operator-norm perturbation controls per-root squared-row error and adding bridges only decreases old within-sheet distances. The other named kernels are copied without change. On the E_n-sector eigenvalues are c±ε_n, and off it T_n is unchanged, so P'_n=I_M⊗A_n+Q_n exactly. Within any old root ball not touching a bridge this reads A_n+C_hat, giving the required marked local operator.

The per-sheet escaped total squared-block mass of Q_n is Tr(C_hat−C_hat²), by its exact projection identity: the full same-sheet diagonal of Q_n² is C_hat while the within-sheet contribution is C_hat². If C_n is tight no additional limiting mass is lost within a sheet. Without that assumption the total deficit below is still exact, although the leakage may be split between inter-sheet and within-sheet terms. The normalized full squared-row trace of P'_n equals its normalized trace, tending to the trace of A+B; the visible limit's squared-row trace is trace(A+B²). This is precisely the prescribed defect, not just an inequality. If B is itself a projection there is no defect and the cut is tight. The paired bank assumption is load-bearing; arbitrary B not jointly approximable is not claimed.

## B. Sharp entropy interval at a single HALF atom
Even on connected degree-two cycles, the same tightly convergent T_n→cI, and same local sharp-cut limit P_n→I/2 (lost squared-row mass 1/4), allow any limiting normalized Shannon entropy of the actual projection DPP in **[1/2,1] bits per vertex**. So neither the original tight operator, nor the limiting sharp cutoff, nor the exact missing second moment determines its global entropy in a genuinely nontight cut. This does not contradict Mészáros's theorem, whose cut projection would have to be tight.

### Upper and lower firewall
For an orthogonal projection P on N sites, its DPP is supported on rank(P)-element sets S, with probability det(P_S). Hadamard determinant gives -log2 Pr(S) >= sum_(i∈S) -log2 P_ii (zero-probability sets omitted). Taking expectation yields entropy ≥ sum_i -P_ii log2 P_ii. The complement gives a corresponding (1−P_ii) bound. Subadditivity gives ≤sum_i h2(P_ii). If a uniform diagonal converges to 1/2, these bounds divided by N converge to 1/2 and 1 respectively. Thus nothing outside the stated interval can occur.

### A low entropy invisible-pair construction
On cycles of even size N, match antipodes; the projection on the constant line in each independent two-site pair has diagonal 1/2 and offdiag 1/2 only on the remote named mate. Its local limit is I/2, exactly one site per pair, entropy N/2. The perturbation T=cI+ε(2P−I) with ε→0 is tight, and its sharp cut is exactly P.

### A high entropy invisible-block construction, using REAL Gaussian matrices only
For even block size k=2r, take a Haar real r-plane projection Q in R^k. We show the existence of deterministic choices with average diagonal squared error O(1/k) and entropy ≥ log2 binomial(k,r)−O(log k).

For a fixed r-set S, let U be the k×r matrix of Haar orthonormal columns; DPP probability p(S)=det(U_S^TU_S). Take an iid real Gaussian matrix X of size k×r and polar/Gram-Schmidt decomposition X=UR with U Haar and independent Gram factor R (rotational invariance conditional on Gram). Hence det(X_S^TX_S)=p(S)det(X^TX). For a d×r real Gaussian matrix the squared volume has independent χ²_(d-i+1) factors by successive Gaussian orthogonal projection, with second moment of χ²_a equal to a(a+2). Comparing d=r and d=k therefore gives
```
E[p(S)^2] =
 product_(i=1)^r [(r-i+1)(r-i+3)]/[(k-i+1)(k-i+3)]
 = binomial(k,r)^(-2) *
 (r+1)(r+2)(k-r+1)(k-r+2)/(2(k+1)(k+2)).
```
So the expected collision probability sum_S p(S)^2 is at most O(k²)/binomial(k,r). Jensen gives Shannon entropy at least minus the logarithm of that collision probability. For the diagonal, Haar spherical coordinate fourth moments E u_i^4=3/[k(k+2)], E u_i²u_j²=1/[k(k+2)] give Var(Q_ii)=2r(k-r)/[k²(k+2)]. Markov bounds with factor 4 on both the collision probability and average diagonal squared error yield a positive probability of both controls, hence a deterministic Q_k sequence with entropy/k→1 and most diagonal entries approaching 1/2. No spectrum-to-entropy conjecture enters this proof.

For an actual cycle of length N=kL, lay out L disjoint operator blocks by residue classes mod L: block b has physical sites b,b+L,...,b+(k-1)L. Let k,L both tend to infinity; every fixed root ball eventually sees at most one site per operator block, so Q's offdiagonal entries escape the observed ball. At each block use either Q_k (high entropy) or the block of r independent two-site constant-line projections (low). The block-diagonal projection yields independent block DPPs. Choosing any limiting proportion t of high blocks gives local operator I/2 and normalized entropy (1+t)/2, i.e. the full interval. Define T_n=cI+ε_n(2P_n−I) exactly as in the pair example. Its tightness follows from ||T_n−cI||=ε_n; each cycle connected. The local cutoff diagonal and second-moment defect are identical across ALL entropy values. This is an explicit sharp nonidentification at a spectral atom.

## C. Three historical mechanisms
- [August small-sheet typed stars and four-bit Fourier cone](https://github.com/eliottcassidy2000/math/commit/d106fa064fac5270e50b850d44ff3489215780b8): a named sheet assignment must preserve actual compatibility, not just aggregate local counts; the Walsh lift now realizes every admitted partial atom selection on the common bank.
- [June Helly entropy accounting and minimal obstruction rank](https://github.com/eliottcassidy2000/math/commit/16f9f48a61ec90aaa7179dbbdd9e55da698564aa): certificate entropy can differ from rank and support size; here the same missing second moment leaves a whole entropy interval.
- [March fractal tournament codec layer entropy and score transfer](https://github.com/eliottcassidy2000/math/commit/d60aac1532e1557c88edaf49f6dcbb42a16d067f): local score read discards residual entropy even when it retains the observed marginal; here the remote operator blocks explicitly carry that hidden entropy.

This establishes a constructive boundary of tight local calculus for singular cuts. The continuous full-operator determinant/joining issues and global all-prime gluing are separate; no general graph-entropy continuity for nontight kernels is implied.
