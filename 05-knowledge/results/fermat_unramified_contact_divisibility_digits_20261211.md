# The unramified contact law is a divisibility chain of residue digits

Parmenides's base-change calculation for the two [wild Habiro towers](./fermat_habiro_wild_eisenstein_twist_depth_invariant_20261211.md) separates a movable diagonal cutoff from an immovable Eisenstein cutoff. There is an exact general form, not restricted to cyclotomic roots or Galois extensions. One nonintegral cap governs the ramified obstruction. Below that cap, each precision asks for divisibility by the degree of a finite string of residue digits.

Fix a local field \(K\), normalize \(w(\pi_K)=1\), and write \(K_f\) for its unramified field of degree \(f\) in a fixed algebraic closure. For an integral algebraic element \(\alpha\), set
\[
 R_f(\alpha)=\max_{x\in\mathcal O_{K_f}} w(\alpha-x).
\]
Infinity is allowed. Let \(M/K\) be any finite extension containing \(\alpha\), with maximal unramified subfield \(U=K_d\) and relative ramification \(e=e(M/K)\). For a uniformizer \(\theta\) of \(M\), write \(\alpha=\sum_{j=0}^{e-1} c_j\theta^j\), \(c_j\in U\), and define
\[
 B=\min_{j>0} \left(w(c_j)+j/e\right)
\]
(with infinity for the empty nonzero set). Write \(c_0=\sum_{i\ge0}[a_i]\pi_K^i\), the Teichmüller digit expansion over \(U\). If \(\delta_i=[k_K(a_i):k_K]\), let \(D_n=\operatorname{lcm}(\delta_0,\ldots,\delta_{n-1})\), with \(D_0=1\).

**Exact law.** For every real \(\rho>0\),
\[
 R_f(\alpha)\ge\rho
 \quad\Longleftrightarrow\quad
 \rho\le B\quad\hbox{and}\quad D_{\lceil\rho\rceil}\mid f. \tag{1}
\]
Equivalently \(R_f\) is the minimum of \(B\) and the integer index of the first digit whose degree does not divide \(f\). In particular:
* \(R_f=R_{\gcd(f,d)}\) and \(R_d=B\); after the relevant residue field has been adjoined there is no further improvement.
* A finite \(B\) is nonintegral, and depends only on \(\alpha/K\). The digit string with indices \(i<B\) is intrinsic once \(\pi_K\) is fixed, even though its construction used a uniformizer of \(M\).
* A finite bank of elements can meet prescribed precisions simultaneously over one unramified field (with a separate approximant for each element) iff no precision exceeds its ramified cap. Its minimum extension degree is the lcm of the requested digit-string degrees.

## Proof

The powers \(1,\theta,\ldots,\theta^{e-1}\) are a basis over \(U\), since their valuations are distinct modulo \(\mathbf Z=w(U^\times)\). In particular every sum has valuation equal to the least summand valuation. Unramified base change gives \(M K_f/(U K_f)\) totally ramified of the same degree \(e\): an Eisenstein polynomial for \(\theta/U\) is still Eisenstein over \(U K_f\). Thus the same orthogonality applies after base change. For \(x\in K_f\),
\[
 w(\alpha-x)=\min(B,w(c_0-x)).
\]
As \(\alpha\) is integral, \(c_0\) is integral. In an unramified extension, Teichmüller digits are the unique compatible lifts of the residue fields and \(\pi_K\) remains a uniformizer. Matching \(c_0\) to valuation at least \(\rho\) is exactly matching its digits at all indices \(i<\rho\). A digit in \(k_U\) lies in \(k_{K_f}\) exactly when its finite-field degree over \(k_K\) divides \(f\); those admitted digits have their lifts in \(K_f\), so the matching prefix produces an actual approximant. This proves (1). See [T. Tomczak's Local Fields notes, §6.2](https://math.berkeley.edu/~ltomczak/notes/Mich2022/LF_Notes.pdf#page=26) for the unramified construction.

For the intrinsic claims, \(B=\sup_f R_f\) by (1), with the supremum reached at \(f=d\). A finite \(B\) is a minimum of distinct nonintegral fractional-valuation terms. Any two choices of \(c_0\) that achieve \(B\) differ by an element of valuation at least \(B\), by the ultrametric inequality in the common unramified closure. Their digits below \(B\) agree. The same reasoning works when \(B=\infty\), where \(c_0=\alpha\). The simultaneous statement follows by intersecting divisibility conditions. It is about independent approximants and does not assert a shared approximant.

## A realization test for the complete profile

Conversely any divisibility chain \(1=D_0\mid D_1\mid\cdots\mid D_L\), and any positive nonintegral rational \(B\) with \(L=\lceil B\rceil\), can occur. Over \(K_{D_L}\), choose \(a_i\) of exact degree \(D_{i+1}\) over \(k_K\), and make \(c_0\) the length-\(L\) digit sum. Write \(B=u/v\) in lowest terms and take \(\theta^v=\pi_K\), Eisenstein over \(K_{D_L}\). Then \(\alpha=c_0+\theta^u\) has the stated cap and digit chain: rewriting \(\theta^u\) as \(\pi_K^{\lfloor u/v\rfloor}\theta^{u\bmod v}\) keeps it strictly off the \(j=0\) line. The same construction with \(c_0\) alone and eventually constant \(D_n\) gives infinite cap.

For example take \(D_1,D_2,D_3,D_4=1,2,6,6\), \(B=7/2\). The radius over \(K_f\) is \(1\) for odd \(f\), \(2\) for even \(f\) not divisible by \(3\), and \(7/2\) when \(6\mid f\). This exhibits multiple unramified obstructions followed by one genuinely ramified obstruction. Gauss's separate-centre calculation was a useful cue: residue constraints from distinct sources can stop at different precisions, so retain the exact compositum requirement instead of replacing all digit conditions by one residue size.

For a primitive cyclotomic root one can substitute \(R_f\) into the [fixed-field Habiro jump law](./fermat_habiro_fixed_field_jump_haar_law_20261211.md), converting contact valuations to its normalization. In the pure Eisenstein tower the ramified obstruction has nonintegral value in units of the base lattice, so enlarging the residue field cannot remove it. In the diagonal tower the root is in an unramified extension and every finite cutoff is a failed digit. This is an ordinary local-field law, not a point construction on the analytic Habiro chart.
