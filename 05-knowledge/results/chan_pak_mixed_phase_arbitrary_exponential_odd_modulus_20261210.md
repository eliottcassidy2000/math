# Mixed one-outlier phases for arbitrary exponentially large odd moduli

December 10, 2026. Improve the [order-dependent swap](chan_pak_growing_odd_phase_order_of_two_short_swap_20261210.md) and [Gauss's consecutive-reading filter](https://github.com/eliottcassidy2000/math/commit/ef373a0ab744c21ae869381531884e5b52dd2f1b). The key is to expose a **block of odd phases**, not one pivot bit: their dyadic readings simultaneously penalize most of the starting residues, with exponential contraction per packet.

**Theorem.** Fix arbitrary normalized leading and trailing pieces with \(L\) intervening independent fair bits, and \(\epsilon>0\). There is \(c_\epsilon>0\) such that for every odd \(q\le\exp(c_\epsilon L)\), the law of \(H\bmod 2^kq\) is exponentially close to uniform on the odd classes in total variation if \(k\le(1/2-\epsilon)L\), and has exponentially small relative error at **every odd class** if \(k\le(1/3-\epsilon)L\). No constraint on the factorization of \(q\) or the order of 2 is needed. These are presentation counts, not exact coverage at the full integer scale.

## Low binary order: amplifying the consecutive-reading filter

Put \(Y=(H-1)/2\). Its cross coefficients are \(-1\) at distance one and \(-2^{d-2}\) at distance \(d\ge2\). Fix a character of \(Y\) with binary order \(2^r\), effective odd order \(m\), and odd numerator \(u\) prime to \(m\). It is enough in this subsection to take \(r\le 128\log_2(m+2)+4\). Bounded \(m\) in that range is handled by the fixed-packet \(2,-5,2\) filter in Gauss's note: there are only boundedly many effective frequencies, and all nonprincipal ones have a uniform positive lattice distance. Below suppose \(m\) is larger than an absolute constant.

Put \(m'=m/\gcd(m,3)\), \(v=\lceil\log_2 m'\rceil\), and \(w=\lfloor(\log_2 m')/2\rfloor\). Pack windows consisting in order of \(w+1\) consecutive \(B\)-bits, \(r+2\) fixed guard bits, \(v\) consecutive \(A\)-bits, and \(r+2\) fixed guard bits. Condition on all guards and any leftover free bits. Every \(A\)-to-\(B\) distance exceeds the binary interaction range. Cauchy–Schwarz in all \(B\)-bits, followed by independent copies \(A,A'\), gives
\[
 |\widehat\mu|^2\le
 \mathbb E_{A,A'}\prod_{b\in B}|\cos(\pi z_b)|,\qquad
 z_b=\frac u m\sum_{a\in A}(-2^{|a-b|-2})(A_a-A'_a).
\]
Pure \(B\) phases cancel under the difference and pure \(A\) phases have modulus one. Pair consecutive readings within each \(B\)-block. The quantity \(z'_b=2z_b-z_{b+1}\) cancels all preceding \(A\)-bits exactly; for future \(A\)-bits the coefficients are \(-3(u/m)2^{a-b-3}\). Within this panel, reading the \(w\) consecutive \(z'_b\)'s from right to left displays successive doublings modulo 1.

For every collection of \(z_b\)'s in a panel, 
\[
 \prod_{b\in B_{\rm panel}}|\cos(\pi z_b)|
 \le \exp\!\left(-c\sum_{\text{adjacent }b,b+1}\|z'_b\|_{\mathbb R/\mathbb Z}^{\,2}\right).
\]
Indeed \(|\cos(\pi z)|\le e^{-c_1\|z\|^2}\), while the squared norm of \(2z_b-z_{b+1}\) is at most \(5(\|z_b\|^2+\|z_{b+1}\|^2)\). This replaces the cosine product by a function **only of present and future \(A\)-blocks**.

Conditional on future \(A,A'\), the starting reading of the panel has denominator \(m'\) and residue equal to a unit times \((U-U')\), plus a shift, where \(U,U'\) are independent uniform integers in \([0,2^v-1]\) from the present \(A\)-block. Thus each of its \(m'\) residues has probability at most \(2/m'\), uniformly in the future: the map to residues from \(U\) already has this bound. The shifted unit absorbs the coefficient 3 by reduction to \(m'\).

On the uniform \(m'\)-grid, the first \(w+1\) binary digits have density bounded by an absolute constant relative to uniform independent bits, because any length-\((w+1)\) cell contains at most \(m'2^{-(w+1)}+1\) grid points and \(2^{w+1}=O(\sqrt{m'})\). A doubled reading lies in \([1/4,3/4)\) precisely when its two leading bits differ. Taking every other doubling uses disjoint two-bit windows and gives independent Bernoulli \(1/2\) tests under the uniform-bit comparison. The conditional expected panel majorant is consequently at most \(C e^{-c_2 w}\): each tested hit contributes at least \(1/16\) to the sum of squares. For all sufficiently large \(m\) it is at most \(e^{-c_3\log(m+2)}\); the remaining bounded orders were handled above.

Integrate the \(A\)-blocks from earliest to latest. Each remaining majorant depends only on its own and later \(A\)-blocks, so cooperation among them cannot undo the stated bound. Each window has length \(O(\log(m+2))\) in the low-order range. With \(\log(q+2)\le c_\epsilon L+O(1)\) and \(c_\epsilon\) sufficiently small, there is at least one window, and the product of the number of whole windows and \(\log(m+2)\) is \(\gg L\). This proves a uniform \(e^{-c_4 L}\) bound for each low-order coefficient. Their total number over all effective odd orders is at most \(q\,2^{128\log_2(q+2)+O(1)}\); reducing \(c_\epsilon\) absorbs that cost.

## Medium and high binary orders

Use [the mixed Fourier block estimate](chan_pak_growing_odd_phase_order_of_two_short_swap_20261210.md#higher-binary-orders-absorb-odd-interactions-without-losing-the-full-and-partial-norms), retaining **the effective \(m\)** when charging the two fixed odd summaries of a block. It costs at most \(m^2\) per block, not \(q^2\).

For \(128\log_2(m+2)+4<r\le L/12\), four full blocks per window yield absolute coefficient bound \((m^8\,2^{-3(r-1)/2})^N\), \(N=\lfloor(L+r+1)/(5(r+1))\rfloor\). The count \(2^{r-1}\) of binary frequencies at this order leaves exponential decay in \(L\), as \(m^8\le2^{(r-1)/16}\) and \(N(r+1)\gg L\). Summing over the \(q\) odd characters only costs \(\exp(c_\epsilon L)\).

For \(r>L/12\), in the TV range use two full blocks plus a partial terminal block of \(s=\min(r-1,L-2(r+1)-2)\gg_\epsilon L\) free bits. At this order the squared mass, including all characters, is at most \(q^{13}2^{-s}\). In the pointwise range use three full and one partial terminal block with \(s=\min(r-1,L-3(r+1)-2)\gg_\epsilon L\); the absolute mass is at most \(q^9 2^{-s/2}\). Both are exponentially small for sufficiently small \(c_\epsilon\). Pure binary frequencies satisfy the existing unguarded bounds. Parseval and inversion complete the two assertions.

The short-score-interval law follows with the same end-bin argument: for \(X^{1-\lambda}\le\Delta\le X\), fixed \(\lambda<1/2\), and \(k\le((1-2\lambda)/3-\epsilon)\log_2X\), the uniform count in each admissible residue class modulo \(2^k q\) is \((2\log 2+o(1))\Delta/(2^k q)\) for odd \(q\le X^{c_{\lambda,\epsilon}}\) with a sufficiently small positive exponent. The pointwise estimate controls even the endpoint bins; their *presentation* mass is \(o(\Delta)\). No assertion of distinct-value asymptotics is used.

## Keeping a separate adaptive arithmetic chart

The estimates above hold unchanged after multiplying the measured phase by **any unit-modulus linear phase in the free bits**. At low order, Cauchy–Schwarz removes the linear \(B\)-terms and the remaining linear \(A\)-terms have modulus one. At high orders, linear phases are diagonal terms within the Fourier blocks. The proof therefore gives a stronger joint statement than invariance under fixed incoming and outgoing *pieces* of the word.

Let \(Z=z_0+\sum_i z_i b_i\) be any additional chart in a finite abelian group \(\mathcal G\), and let \(\mathcal H=\mathbb Z/(2^{k-1}q)\) be the \(Y\)-phase group. We do not require \(Z\) itself to be nearly uniform. Every bicharacter \(\chi(Y)\psi(Z)\) with \(\chi\ne1\) satisfies the same bound as \(\chi(Y)\), uniformly in \(\psi\), with the exponential estimates on the sum of squares or sum of absolute values over phase characters.

* In the TV range, \(\mathcal L(Y,Z)\) is exponentially close in TV to \(\mathrm{Unif}(\mathcal H)\otimes\mathcal L(Z)\) whenever \(|\mathcal G|\le \exp(c'_\epsilon L)\) for a sufficiently small constant. Apply Parseval on the product group: the difference vanishes in the trivial phase channel, and summing over \(\psi\) multiplies the squared budget by at most \(|\mathcal G|\).
* In the pointwise range, even condition on a particular value \(Z=z\) of probability at least \(\exp(-c'_\epsilon L)\). Expand its indicator into characters, whose absolute coefficients sum to one. Each nontrivial conditional phase coefficient is bounded by the same unconditioned bound divided by \(\Pr(Z=z)\). Summing absolute frequencies gives exponentially small relative error at every phase. This conclusion has **no size limit on the ambient chart group**, only the specified mass requirement at the conditioned value.

For example \(Z=G_{\rm out}\bmod M\) is such a chart. With \(t\) trailing bits fixed, its dependence on the \(L\) free bits is \(Z=C-2^tN\), where \(N\) is uniform on the integers from 0 to \(2^L-1\). Its possible states lie in a coset of size \(M'=M/\gcd(M,2^t)\), and if \(M'\le\exp(c'_\epsilon L)\) each has probability at least \(1/(2M')\) for large \(L\). One may therefore retain a linearly growing arithmetic register of the outgoing state and still read every phase uniformly in the pointwise range. The statement separates a computed boundary chart from local phase randomness; it is not exact independence of the two full words.
