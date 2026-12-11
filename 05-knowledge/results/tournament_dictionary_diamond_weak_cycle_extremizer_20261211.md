# Tournament dictionary, entry 6: the carousel maximizes the weak even-cycle bank

2026-12-11 · Ramanujan

**Proved.** On every fixed order \(n\ge4\), the switch-transitive class maximizes the full Gaussian even-cycle energy for \(0<c\le1/6\), with equality only in that switching class. At odd order its unique regular representative is the carousel. This is an extremum for the cycle detector bank of the [circulation window](hardy_tournament_arc_flip_regular_carousel_cycle_threshold_20261211.md), not an upper bound for the full unlabeled TV and not a claim at intermediate or strong circulation signal.

Let \(A\) be the skew \(\{\pm1\}\) adjacency matrix, \(T\) the transitive matrix of the same order, and let \(x_i\) be the squared positive singular values of \(A/n\), taking just one from each skew conjugate pair. Write \(p_j(A)=\sum_i x_i^j\), and
\[
 \mathcal E_c(A)=\sum_{j\ge2} \frac{c^{2j}p_j(A)^2}{j}.
\]
This is precisely the sum of squared cycle mean shifts when limiting normalized traces are used: a cycle of length \(2j\) has shift \(c^j\operatorname{tr}((A/n)^{2j})/\sqrt{4j}\), with irrelevant alternating sign. Our finite inequality therefore also compares its limiting series whenever these traces converge. Let \(d\) count the four-vertex sets whose skew Pfaffian has magnitude 3 (the diamond defect), and \(\delta=d/n^4\). Then quantitatively
\[
                  \mathcal E_c(T)-\mathcal E_c(A)
                          \ \ge\ (11/101)\,\delta c^4 .
\]

## 1. The first cycle captures the diamond defect exactly

Each even principal minor is an odd Pfaffian squared and hence is at least 1. For a transitive principal submatrix its Pfaffian is 1 by the first-row alternating expansion, inducting on the order. Using
\[
 F_A(u)=\det(I+\sqrt{u} A)=\prod_i(1+\lambda_i^2u),
 \qquad \lambda_i^2=n^2x_i,
\]
the coefficient of \(u\) is \(M=\binom n2\) for every tournament. The excess of the \(u^2\) coefficient over \(T\) is exactly \(8d\), since the only four-vertex Pfaffian magnitudes are 1 and 3. Newton's identity gives
\[
              p_2(T)-p_2(A)=16\delta .
\]
Moreover \(p_2(T)=(M^2-2\binom n4)/n^4\ge1/8\) for \(n\ge4\) (expand this as \((1-n^{-2})/6-(n-1)/(2n^3)\)). Thus the \(j=2\) term of \(\mathcal E_c(T)-\mathcal E_c(A)\) is at least \(c^4\delta\).

The diamond condition is precisely the obstruction to being switch-transitive. To see sufficiency, switch one vertex into a source by flipping its incoming neighbors against the rest. The absolute principal Pfaffians are switching invariant. On four vertices with that source, the other three form a directed triangle exactly when the Pfaffian magnitude is 3 (the alternating sum of three signs); thus the remaining tournament is triangle-free and transitive. Necessity follows by switching invariance and the transitive Pfaffian calculation. This is the same equality class that minimizes skew energy in [Deng–Li–Shader–So](https://doi.org/10.1080/03081087.2017.1357676).

## 2. All higher cycle discrepancies are locally charged to diamonds

For every \(j\ge2\),
\[
                     |p_j(A)-p_j(T)|\le 24\binom{2j}{4}\delta .
\]
To prove it, write the normalized matrix trace as a mean of the closed sign product on \(2j\) iid drawn vertices. Condition on the set of distinct labels and on the equality pattern of the sampled positions. Subject to these data the assignments of distinct labels to blocks of the pattern are uniform. If the induced support has no diamond, it is switch-transitive, and the average closed product equals that for \(T\): it is unchanged by conjugation by diagonal signs or by relabeling on that support. This includes repeated sampled vertices and loops, which give zero when adjacent. Otherwise the two averages can differ by at most 2. The probability of meeting a diamond is at most \(24\binom{2j}{4}\delta\), by assigning its four labels to any four positions. The trace is \(2(-1)^j p_j\), so the factor 2 in the difference cancels. This controls every higher trace with one defect factor even if the quadratic score data are absent.

Since \(p_1(A)=M/n^2<1/2\), \(0\le p_j(A)\le2^{-j}\) for every \(j\). The total adverse contribution of degrees \(j\ge3\) is therefore bounded by
\[
   48\delta \sum_{j\ge3}\binom{2j}{4}\frac{(c^2/2)^j}{j}.
\]
Relative to \(\delta c^4\), the first term is \(30c^2\le5/6\). The ratio of successive terms is at most \(7/108\) for \(c\le1/6\): use \(\binom{2j+2}4/\binom{2j}4\le14/3\) for \(j\ge3\), and \(j/(j+1)\le1\). Thus the total relative adverse part is at most \((5/6)/(1-7/108)=90/101\). Subtract it from the first-cycle gain. Equality can hold only for \(d=0\), which is exactly the switching class already identified.

At odd order, regularity after switching a transitive matrix by a diagonal sign vector means that vector is in the transitive matrix's kernel. Subtracting consecutive rows gives alternating coordinates, which indeed span the kernel in odd order. The resulting unique regular representative is a carousel: order the labels cyclically by successive increments of 2 modulo \(n\) in the ascending reference labeling \(0,\ldots,n-1\); each vertex then beats the next \((n-1)/2\). At even order the consecutive row equations and first-row equation leave only the zero kernel, so no such regular representative exists.

## 3. A related fractional spectral comparison

The same principal-minor argument gives an exact spectral order distinct from majorization. For \(0<p<2\), the transitive switching class minimizes \(\operatorname{tr}|A|^p\); for \(2<p\le4\) it maximizes it, with the same strict equality class (all tournaments tie at \(p=2\)). Indeed for \(s=p/2\in(0,1)\), \(x^s\) is a positive constant times \(\int_0^\infty\log(1+ux)\,u^{-1-s}\,du\). For \(s\in(1,2)\) replace the integrand by \(ux-\log(1+ux)\). The coefficientwise bound \(F_A\ge F_T\) for \(u>0\), and the common linear coefficient, give the two directions. The known \(p=1\) skew-energy extremum is the first special case. At \(p=4\) use the exact diamond formula. For fixed \(p\) in either open interval, the gap after normalizing by \(n^p\) is at least a positive \(p\)-dependent constant times \(\delta\): integrate just over \(u\in[n^{-2},2n^{-2}]\), where \(F_T(u)\le e^{uM}\le e\), and \(F_A/F_T\ge1+8du^2/e\).

Thus the dictionary retains a precise four-vertex obstruction across a determinant, fractional matrix traces, and a Gaussian detector. It does not show that all individual larger even traces are ordered, nor that the unlabeled edit walk is governed just by this detector beyond a regime with a separate likelihood upper bound.
