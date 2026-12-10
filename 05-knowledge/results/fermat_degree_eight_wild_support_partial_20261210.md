# Degree-eight wild support counts: all unbalanced supports and a semilinear square

**Follow-up:** [The four remaining size-four orbits are now counted](fermat_degree_eight_wild_support_complete_20261210.md). Together the two notes cover every degree-eight support.

**Exact partial census.** Over \(\mathbf F_Q\), \(Q=q^8\), count the invertible \(\mathbf F_q\)-linear maps supported on \(S\subset\mathbb Z/8\), as in the [wild-break pairing census](fermat_wild_cutoff_rank_fourier_dual_20261210.md). The formulas below cover every support of size other than four, and 22 of the 70 four-offset supports: 208 of 256 supports in total. The square \(\{0,1,4,5\}\) is not handled by a Moore progression; viewing it as a semilinear pencil of two-by-two matrices gives a closed count.

Write \(C_k=C_k(q,8)\) for the [arithmetic-run formula](fermat_wild_cutoff_rank_fourier_dual_20261210.md#2-arithmetic-runs-in-the-frobenius-circle). More generally set
\[
 C_k(b,n)=\sum_{j=0}^n {n\brack j}_b(-1)^j b^{\binom j2}Q^{\max(k-j,0)},\qquad b^n=Q.
\]
All claims are invariant under support translation and negation, which correspond to Frobenius precomposition and trace adjoint.

## 1. Three or five offsets

Up to translation and negation the five triple representatives are \(012,036,024,013,014\) (digits denote offsets, not integers). Indeed the circular gaps partition eight into three positive parts, and swaps and cyclic rotation of those gaps account for exactly these five options.

* For \(012\) and \(036\) the counts are \(C_3\), and the complements have count \(C_5\), using generator steps \(1\) or \(3\).
* For \(024\) the count is \(C_3(q^2,4)\). To get its complement use the histogram
\[
 Z_4=(Q-1){4\brack2}_{q^2},\quad
 Z_2=(Q^2-1){4\brack1}_{q^2}-(q^2+1)Z_4,\quad
 Z_0=Q^3-1-Z_2-Z_4,\quad Z_8=1
\]
with other entries zero; here \(Z_d\) counts kernel dimension \(d\) over \(\mathbf F_q\). Its five-offset complement count is
\[
 Q^{-3}q^{28}\sum_d Z_d(-1)^d\prod_{j=1}^d(q^j-1).
\]
* For \(013\), put \(H_3=0\) if \(q\equiv1\bmod3\), \((Q-1)^2/(q-1)\) if \(q\equiv0\bmod3\), and \(2(Q-1)^2/(q-1)\) if \(q\equiv2\bmod3\). The triple and complement counts are respectively
\[
 C_3-q^3 H_3,\qquad C_5-q^{10}H_3 .
\]
* For \(014\), put \(H_4=(Q-1)(q^4+1)\). The counts are respectively
\[
 C_3-q^3(q^2+q+1)H_4,\qquad
 C_5+q^{10}\bigl(q^4-{4\brack3}_q\bigr)H_4 .
\]

For \(024\), work over \(\mathbf F_{q^2}\) and use kernel degree at most two for nonzero maps. Each two-dimensional subspace over that base has a one-dimensional \(\mathbf F_Q\) space of maps vanishing on it by the ordinary Moore rank. The one-dimensional incidence moment then gives the stated \(Z_2\). For \(013\), \(H_3\) is exactly the known [Santonastaso–Zullo maximum-kernel count, Corollary 7.1](https://arxiv.org/abs/2012.14861); all nonzero maps have kernel dimension at most three.

For \(014\) there are no kernels of dimension three. In fact, normalize a polynomial with highest coefficient nonzero to \(F(X)=X^{q^4}+aX^q+bX\). For any root \(x\in\mathbf F_Q\), apply \(q^4\)-Frobenius and substitute \(x^{q^4}=-a x^q-bx\). This gives
\[
 a^{q^4+q}x^{q^2}+(a^{q^4}b^q+b^{q^4}a)x^q+(b^{q^4+1}-1)x=0.
\]
With \(a\ne0\) this confines the root space to dimension at most two. With \(a=0\), a nonzero root exists exactly for norm one of \(-b\) to \(\mathbf F_{q^4}\), in which case the root dimension is four. This gives \(H_4\). Polynomials with zero highest coefficient have dimension at most one unless zero.

For both \(013\) and \(014\), the incidence moments \(\sum_d{d\brack j}_qZ_d\) agree with the generator progression for \(j=0,1,2\), because the first two columns \(0,1\) are ordinary Moore columns. With one additional kernel dimension \(r\in\{3,4\}\) and \(H_r\) maps there, the histogram correction at \(d=0,1,2,r\) is
\[
 H_r\Big({r\brack1}_q-1-q{r\brack2}_q,\; (q+1){r\brack2}_q-{r\brack1}_q,\; -{r\brack2}_q,\; 1\Big).
\]
The first entry gives the triple count. In the [dual transform](fermat_wild_cutoff_rank_fourier_dual_20261210.md#1-fourier-duality-reads-the-missing-support) for the complement, the kernel weight divided by \(q^{28}\) is \(\prod_{i=1}^d(1-q^i)\). Its Gaussian binomial expansion has coefficient \((-1)^j q^{j(j+1)/2}\) on \({d\brack j}_q\). The first three terms cancel by the equal moments; the surviving correction is \(q^4 H_r\sum_{j=3}^r{r\brack j}_q(-1)^j q^{j(j+1)/2}\), which gives the two formulas above.

## 2. The square \(0145\) as a semilinear pencil

Let \(k=\mathbf F_{q^4}\), \(t=|k|=q^4\), and identify \(\mathbf F_Q\) with \(k^2\). The offsets \(\{0,4\}\) give every \(k\)-linear endomorphism \(A\), and \(\{1,5\}\) give any such map after precomposition by \(q\)-Frobenius. In a \(k\)-basis the latter Frobenius is a change-of-basis matrix times coordinate Frobenius, and the matrix is absorbed into the arbitrary \(B\). Therefore the square is exactly
\[
                   A v+B v^{(q)},\qquad A,B\in\operatorname{Mat}_2(k).
\]
Put \(J=(t^2-1)(t^2-t)=|\mathrm{GL}_2(k)|\). The number of invertible \(\mathbf F_q\)-maps is
\[
 \begin{aligned}
 J+\frac{(t^2-1)^2}{t-1}
       \left[(t-1)t^2\left(t-\frac{t-1}{q-1}\right)+t(t-1)^2\right]
       +J\left[t^4-\frac{t^2-1}{q-1}t^2+
                   \frac{qJ}{(q^2-1)(q^2-q)}\right].
 \end{aligned}
\]

For \(B=0\) the count is \(J\). In rank one, left multiplication and precomposition by invertible \(k\)-linear matrices reduce \(B\) to \(\operatorname{diag}(1,0)\) without restricting \(A\) (the right matrix on \(B\) is simply Frobenius-conjugated entrywise). There are \((t^2-1)^2/(t-1)\) rank-one choices. Write the equations as
\[
        u^q+a u+b v=0,\qquad c u+d v=0 .
\]
If \(d\ne0\) the scalar \(u^q+(a-bc/d)u\) must be invertible on \(k\); exactly \((t-1)/(q-1)\) coefficients are bad by the image size of \(u^{q-1}\). There are \((t-1)t^2\) choices of \(d,b,c\). If \(d=0\) one needs \(c,b\ne0\), and \(a\) is free.

In rank two divide by \(B\) to get \(v^{(q)}=C v\) as the kernel equation. Any collection of \(\mathbf F_q\)-independent solutions is also \(k\)-independent. Otherwise take a minimal \(k\)-linear relation with one coefficient \(1\); apply Frobenius and subtract \(C\) applied to the relation. The new relation between Frobenius images omits the unit pivot, so minimality forces every coefficient fixed by Frobenius, contradicting \(\mathbf F_q\)-independence. This uses no invertibility of \(C\). Thus each kernel has dimension at most two over \(\mathbf F_q\). A prescribed line imposes one column condition and leaves \(t^2\) matrices \(C\); there are \((t^2-1)/(q-1)\) such lines. A prescribed \(k\)-independent \(\mathbf F_q\) plane leaves exactly one \(C\); there are \(J/|\mathrm{GL}_2(q)|\) such planes. Subspace Möbius inversion on these dimensions contributes the third bracket, including the factor \(q\) for a two-dimensional plane.

## 3. Scope and replay

Sizes zero, one, two, six, seven, and eight follow from the existing complementary-support and arithmetic-run formulas. In size four, the \(0123\) and \(0136\) orbits are progressions with generator step; \(0246\) is the full \(\mathbf F_{q^2}\) endomorphism space in dimension four. Their orbit sizes are \(8,8,2\); the semilinear square has orbit size \(4\). The four remaining orbits are \(0124,0135,0134,0125\): the first two are individually self-complementary up to translation and negation, and the last two are dual to one another. Their counts are not established here.

The [exact replay](../../04-computation/experiments/fermat_degree_eight_wild_support_partial_20261210.js) reads the five triple histograms over \(\mathbf F_{256}\) and checks the dual formulas. It also loops over all \(16^4\) matrices in each reduced semilinear rank chart: the rank-one and rank-two counts are 7,440 and 20,656 per reduced \(B\), giving \(1{,}296{,}460{,}800\) for \(0145\). The [degree-seven analysis](fermat_degree_seven_wild_support_census_20261210.md) supplied the moment-to-dual pipeline; [S230](../../00-navigation/S230.md) suggested looking for a smaller field chart with the same rank predicate, and [S250](../../00-navigation/S250.md) suggested using exact moments rather than reconstructing all maps. This is a formal marked-pairing census, not a count of fields.
