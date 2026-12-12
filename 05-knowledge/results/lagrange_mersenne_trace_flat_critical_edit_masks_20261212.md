# A deterministic finite-field mask reaches the critical edit shift

**Proved.** At Mersenne bit lengths \(k=2^d-1\), an explicit collection of \(r\) binary trace equations chooses sparse flips from the alternating completion. For any \(c>0\) there is a subsequence with exactly \(h\sim ck/\log k\) flipped bits whose distance shortfall to a uniform completion class has the limit \(|N(0,1)|+2\sqrt{2c}\). It also has the fine centered Gumbel correction. This gives a deterministic counterpart to [scattered random critical edits](lagrange_alternating_root_critical_sparse_edits_20261212.md), inspired by [Fermat's binary-trace Mersenne clocks](https://github.com/eliottcassidy2000/math/commit/a514e725bb8769c41b2ed7569f7ce1439ac4e930). We do not assert that these masks are nested or invariant under squaring.

## The exact overlap spectrum is a rational-function count

Take a primitive \(\alpha\) of \(F=\mathbb F_{2^d}\), and \(1\le r<d/2\). Let \(V=\langle1,\alpha,\ldots,\alpha^{r-1}\rangle_{\mathbb F_2}\) and put
\[
 L=\{i\bmod k:\operatorname{Tr}(\alpha^{i+a})=0\text{ for all }0\le a<r\}.
\]
By nondegeneracy of the trace pairing, \(L\) corresponds to \(V^\perp\setminus\{0\}\), so \(h=2^{d-r}-1\). The overlap with a nonzero shift by \(j\) has size \(2^{d-2r+b}-1\), where \(b=\dim(V\cap\alpha^j V)\); using \(\alpha^{-j}\) instead gives the same dimension.

If \(b>0\), then \(\alpha^j=f(\alpha)/g(\alpha)\) for nonzero coprime binary polynomials \(f,g\) of degree \(<r\). This reduced quotient is unique: cross-products have degree \(<d\), so equality at \(\alpha\) is equality of polynomials. Conversely take such a quotient and let \(s=\max(\deg f,\deg g)\). The equations \(g(\alpha)v=f(\alpha)w\), \(v,w\in V\), are polynomial equalities, again by the degree bound. Coprimality gives \(v=f(\alpha)q(\alpha)\), \(w=g(\alpha)q(\alpha)\) with \(\deg q<r-s\); this proves \(b=r-s\) exactly.

For each \(1\le s<r\) there are precisely \(3\cdot2^{2s-1}\) nonidentity shifts with overlap \(2^{d-r-s}-1\). To count them, of the \(A_s=(2^{s+1}-1)^2\) ordered nonzero polynomial pairs of degree at most \(s\), each can be uniquely factored by its monic gcd. Thus the number \(C_s\) of coprime pairs is \(A_s-2A_{s-1}=2^{2s+1}-1\), with \(A_{-1}=0\); subtract \(C_{s-1}\) for exact maximum degree \(s\). All other nonidentity shifts have overlap \(2^{d-2r}-1\). In particular no nonidentity shift preserves the mask.

## Why the strong correlations do not spoil the extremum

Use the preceding scattered-edit notation: \(S=\sum_i\epsilon_i\), \(T_j=\sum_{i\in L+j}\epsilon_i\), \(R_j=T_j-(h/k)S\), and \(\sigma^2=h(1-h/k)\). For any \(c>0\), choose \(r\to\infty\) and \(d=\lfloor c\,2^r/\log 2\rfloor\); then \(h\log k/k\to c\), \(d>2r\), and \(4^r=O((\log k)^2)\). The Gaussian image of \(S/\sqrt k\) is independent of all the standardized reads \(R_j/\sigma\). Their covariance at separation \(j\) is \((|L\cap(L+j)|-h^2/k)/\sigma^2\).

At an ordinary separation the covariance is \(O(1/h)\): with \(Q=2^d,F_0=2^{d-r}\), the unnormalized covariance is \(-(Q-F_0)^2/[Q(Q-1)]\). At an exceptional separation the correlation has absolute value at most \(1/2\) for large \(k\), since overlap is at most \((h-1)/2\), and the negative part is no larger than at an ordinary separation. There are only \(O(k4^r)\) exceptional ordered pairs in the entire read Gram matrix.

Apply the [rectangle CLT](https://arxiv.org/abs/1412.3661) as in the scattered-edit note: bounded coordinates \(O(\sqrt{k/h})\) in the normalized summands give error \(O((\log^7 k/h)^{1/6})\). For Gaussian comparison at upper and lower normal centering thresholds \(b_k+O(1/b_k)\), sum the [Li–Shao bounds](https://link.springer.com/content/pdf/10.1007/s004400100176.pdf) separately. Ordinary pairs cost \(O((\log k)/h)\) in total. Exceptional pairs cost
\[
 O\big(k4^r\exp[-(b_k+O(1/b_k))^2/(1+1/2)]\big)
   =O\big(k^{-1/3}(\log k)^{8/3}\big).
\]
Both vanish; comparing both signs preserves same-coordinate covariances, so these terms cost nothing. This shows that the two signed extrema of the centered field are asymptotically independent Gumbels at the \(k\)-normal centering, independent of \(S/\sqrt k\). Substitution into the exact formula for \(M\) gives the shifted half-normal radius and the fine Gumbel correction as before. The invariant radius law transfers to uniform classes by the exponentially small Burnside error.

The mask therefore succeeds despite some correlations approaching \(1/2\): their number, rather than the worst correlation alone, matters. For \(d=9,r=4\), the 510 nonidentity rotations have overlap \(15,7,3,1\) with respective multiplicities \(6,24,96,384\). Verified all 3,364 nonidentity overlap reads over \(5\le d\le9\) and \(1\le r<d/2\) using primitive binary fields.
