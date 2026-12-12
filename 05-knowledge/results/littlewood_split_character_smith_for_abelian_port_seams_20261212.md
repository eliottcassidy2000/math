# Split character seams: a Smith formula for arbitrary abelian p-port groups

The [Walsh calculation for elementary abelian ports](https://github.com/eliottcassidy2000/math/blob/1801b0f25defe437e0f040f301f8648ddf92d08b/05-knowledge/results/elementary_abelian_walsh_seams_exact_hidden_powers_20261212.md) has an exact prime-power extension for the **amount** of hidden information. The extension also shows a genuine boundary: the character-valuation filtration need not be the filtration by products of hidden elements. This is a different observer from the [rational cyclotomic sheet gluing](littlewood_prime_power_cyclotomic_seam_hidden_digits_20261212.md).

## 1. Smith weights on a common split coefficient ring

Let \(G=\prod_{i=1}^d C_{p^{a_i}}\), \(A=\max_i a_i\), and \(\mathcal O=\mathbb Z_p[\zeta_{p^A}]\) with \(\pi=\zeta_{p^A}-1\). The all-character read is the square \(\mathcal O\)-linear map
\[
\mathcal O[G]\longrightarrow\mathcal O^{\widehat G},\qquad
f\longmapsto(\chi(f))_{\chi\in\widehat G}.
\]
If \(0\le j_i<p^{a_i}\), its Smith exponents, listed with multiplicity and not necessarily in sorted order, are
\[
w(\mathbf j)=\sum_i p^{A-a_i}\sum_{s=1}^{j_i}p^{v_p(s)}.
\]
Thus the kernel at precision \(\pi^k\) has \(\sum_{\mathbf j}\min(k,w(\mathbf j))\) residue-field digits per regular-to-regular entry.

Proof in one factor: put \(\zeta=\zeta_{p^a}\) and use the Newton basis \(N_j(x)=\prod_{0\le t<j}(x-\zeta^t)\). It is unitriangular in the power basis. The evaluation matrix at \(\zeta^i\), \(0\le i<p^a\), is lower triangular. The valuation in row \(i\ge j\), column \(j\) is \(p^{A-a}\sum_{s=i-j+1}^{i}p^{v_p(s)}\). Indeed \(\zeta^s\) has order \(p^{a-v_p(s)}\); the root-difference valuation follows from the Eisenstein polynomial for \(\zeta_{p^{a-v_p(s)}}-1\) and ramification degrees. Every interval of \(j\) consecutive integers contains at least \(\lfloor j/p^h\rfloor\) multiples of \(p^h\). Expanding \(p^{v_p(s)}=1+\sum_{h=1}^{v_p(s)}(p^h-p^{h-1})\) gives the minimum on the interval \(1,\ldots,j\), attained on the diagonal. Divide each column by its diagonal power of \(\pi\); the resulting lower triangular matrix has unit diagonal and is invertible over \(\mathcal O\). This proves the exponents without dividing the original input by the group order. Tensor the invertible changes of basis for independent factors, and add their exponents.

The total exponent is \(|G|v_\pi(|G|)/2\), also obtained by the Fourier orthogonality pairing. At residue precision all character values reduce to augmentation, so the hidden ideal is the augmentation ideal of the modular group algebra. Since this is the truncated polynomial algebra in the generator differences with cutoffs \(p^{a_i}\), its longest nonzero power is \(\sum_i(p^{a_i}-1)\). This is a multiplicative result at residue precision, not at arbitrary precision.

## 2. Four ports over the same ring: the two filtrations diverge

Use \(\mathcal O=\mathbb Z_2[i]\), \(\pi=i-1\), so \(\pi^2\) generates the ideal \((2)\). Compare the two regular groups of order four in this **same** split coefficient ring:
- \(C_4\) has weights \(0,1,3,4\). At precision \(\pi^2\), there are five hidden digits.
- \(C_2\times C_2\) has weights \(0,2,2,4\). At precision \(\pi^2\), there are six hidden digits. This is not the minimal coefficient-ring Walsh normalization, since the valuation of \(2\) is two in the common ring.

For the cyclic group, put \(t=g-1\). In \(\mathcal O/\pi^2 \cong \mathbb F_2[\pi]/(\pi^2)\) the four evaluations collapse to \(t=0,\pi\), and the group algebra is the truncated polynomial ring \(t^4=0\). Thus the hidden ideal is \(K=(\pi t,t^2)\) and
\[
K^2=(\pi t^3)\ne0,\qquad K^3=0.
\]
Yet the image of the \(\pi^4\)-valuation sublattice contains the unscaled \(N_3(g)\equiv t^3-\pi t^2\) modulo \(\pi^2\), by its Newton weight four. That element does not belong to \(K^2\). This proves strict containment: higher cyclic characters do **not** satisfy the Walsh rule identifying every hidden power with a summed valuation threshold. The kernel of the *rational* cyclotomic sheet read remains square-zero here, because that reads one integral cyclotomic component, not separately its two ramified character embeddings.

For the Klein group in this same ring, both generator differences evaluate to zero at precision \(\pi^2\); \(K=(s,t)\), \(s^2=t^2=0\), and \(K^2=(st)\) has two digits, while \(K^3=0\). At precision \(\pi\) both groups hide three digits, but cyclic products can survive for three factors and Klein products for just two. Hence the total number of invisible bits is not itself a substitute for the algebra of how they propagate.

## 3. Inverse: the hidden-digit curve recovers the abelian port group

Write \(D_G(k)\) for the number of hidden residue digits of the full character read at precision \(\pi^k\), with \(D_G(0)=0\). Then
\[
D_G(k)-D_G(k-1)=\#\{\mathbf j:w(\mathbf j)\ge k\},
\]
so all Smith weights can be recovered by successive differences (and the zero count from the known rank). Conversely they determine the invariant factors of \(G\), not just its order.

Indeed their generating polynomial is a product of factors
\[
F_{a}(z)=\sum_{j=0}^{p^a-1}z^{p^{A-a}\sum_{s=1}^j p^{v_p(s)}} .
\]
Each factor has constant term one, its first positive exponent is \(p^{A-a}\), and that term has coefficient one. The least positive exponent in the product therefore gives the largest remaining cyclic order, and its coefficient gives exactly its multiplicity. Divide by those factors and repeat. If the base is assumed to be the minimal splitting ring but \(A\) is not otherwise supplied, the largest Smith exponent divided by \(\log_p|G|\) is \(\varphi(p^A)\), which recovers \(A\) for a nontrivial group. This is an inverse based on *single-entry* hidden counts at varying precision, distinct from the [hidden-power self-block inverse on mixed orbit depths](https://github.com/eliottcassidy2000/math/commit/88bf9cc9de6400a4ef86a4b2a0355b34cdf238b3). It does not assume the higher-power filtration is the Walsh filtration.
