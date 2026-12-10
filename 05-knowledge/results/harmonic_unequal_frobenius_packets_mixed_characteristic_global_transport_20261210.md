# Transporting unequal Frobenius packets over a whole marked chart

[Hadamard's Newton ordering](https://github.com/eliottcassidy2000/math/commit/9dd6369758607a8157917c5b4d36d3fd1544cf16) lifts equal packets of length \(q=p^e\) on an arbitrary valuation tree. The [equal-characteristic split](https://github.com/eliottcassidy2000/math/commit/83a25f86cf222066c52ec34bb636919a04eef130) allows unequal lengths \(q m_i\). Here is an explicit mixed-characteristic rule for those unequal lengths, with a whole-chart determinant test that permits equality in the budget.

Let \(O\) be a mixed-characteristic DVR, \(\rho=v(p)\), and let distinct \(a_i\in O\) carry lengths \(q m_i\), \(q=p^e\), \(m_i\ge1\). Write \(w_{ij}=v(a_i-a_j)\) and \(W_i=\max_{j\ne i}w_{ij}\). Set
\[
H=\max_i\left(\sum_{j\ne i}m_jw_{ij}+(m_i-1)W_i\right).
\]
If \(\rho\ge qH\), the full Smith spectrum of the original jet map is **\(q\) copies of the spectrum for lengths \(m_i\) at the actual nodes \(b_i=a_i^q\)**. The \(b_i\) have pairwise gaps \(q w_{ij}\) in this regime. The one-node case is immediate; residual classes of distinct valuation zero may also be separated by Chinese remaindering before applying the budget independently. This sufficient bound is not claimed sharp.

More intrinsically, one needs only two conditions: the actual power gaps are scaled exactly by \(q\), and \(\rho\) is at least the largest Smith valuation of the divided chart. In that form the theorem gives a comparison between the two entire integral jet lattices.

## Whole-chart comparison

Write each source polynomial uniquely as
\[
F(X)=\sum_{r=0}^{q-1} X^r G_r(X^q),\qquad \deg G_r<\sum_i m_i .
\]
At node \(a_i\), use \(T=X-a_i\). For each block of \(q\) consecutive coefficients of \(T\), make the unit-triangular basis change from powers \(T^r\) to \((a_i+T)^r\), \(0\le r<q\), multiplying each by the common block shift \(T^{q h}\). After this integral change and the harmless reordering, the actual interpolation matrix \(E\) is congruent modulo \(pO\) to \(E_0\), the direct sum of \(q\) divided interpolation matrices at \(a_i^q\). Indeed \((a_i+T)^q\equiv a_i^q+T^q\bmod pO[T]\), and terms of divided Taylor order at least \(m_i\) disappear modulo \(T^{q m_i}\) in this reduction.

Let \(L\) be the largest Smith valuation of \(E_0\). Then \(E_0^{-1}(E-E_0)\) has all entries of valuation at least \(\rho-L\). Under \(\rho\ge L\), the whole ratio \(E_0^{-1}E\) is integral. One must still check invertibility at equality; it is not enough that the perturbation is merely integral. The confluent determinant does exactly this. Its valuation is \(\sum_{i<j}\ell_i\ell_j v(a_i-a_j)\) at jet lengths \(\ell_i\), seen by using ordered Newton powers with one diagonal block per node. If the power gaps are \(q w_{ij}\), then \(v(\det E)=v(\det E_0)=q^2\sum_{i<j}m_i m_jw_{ij}\). Hence the integral ratio has unit determinant even at equality. The two maps differ by a unimodular change.

## Paying the explicit budget

Let \(W=\max_i W_i\). If \(W>0\), then \(H\ge W\), so \(\rho\ge qH\) is strictly larger than \((p-1)p^{e-1}W\). When the gap of \(a_i,a_j\) has positive valuation \(w\), the expansion of \((a_i+\delta)^q-a_i^q\) has unique lowest-valuation term \(\delta^q\): for \(0<u<q\),
\[
v_p\binom qu=e-v_p(u),\qquad
q-u\le(e-v_p(u))(p-1)p^{e-1}.
\]
Thus \(\rho v_p\binom qu>(q-u)w\); multiplying by powers of the integral node cannot lower that valuation. At \(w=0\) the residues have distinct \(q\)-th powers. This proves the exact power-gap assertion.

For the divided chart, a unit jet at \(b_i\) and zero jets elsewhere is recovered by the standard Hermite cardinal polynomial. Put \(L_i(X)=\prod_{j\ne i}(X-b_j)^{m_j}\). For unit data at order \(u<m_i\), multiply \((X-b_i)^u L_i(X)\) by the truncated reciprocal \(1/L_i(b_i+T)\) through degree \(m_i-u-1\), with \(T=X-b_i\). This has the required jets and degree \(<\sum m_i\). Its denominators cost at most
\[
\sum_{j\ne i}m_j v(b_i-b_j)+(m_i-1)\max_{j\ne i}v(b_i-b_j)\le qH:
\]
the first term pays the reciprocal's constant denominator, and each successive Taylor order adds at most the largest gap, by the negative binomial formula and integrality of its coefficients. This bounds every inverse entry and so \(L\le qH\).

For an equidistant divided chart in good characteristic, the [Ferrers-tail theorem](https://github.com/eliottcassidy2000/math/commit/e3d3d874e900dac606e4b749c78257d5fdb8d443) then explicitly gives all repeated orders. At lower ramification this method can fail even to produce distinct actual power nodes: over the 2-adics the nodes \(1,-1\) have equal squares. That is a reason to distinguish this power-coordinate comparison from a Newton transport that retains the original chart addresses.
