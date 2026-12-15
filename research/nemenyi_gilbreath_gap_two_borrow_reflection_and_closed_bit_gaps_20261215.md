# A borrow reflection gives exact bit gaps at both ends of the dyadic bank

The [all-precision sign theorem](https://github.com/eliottcassidy2000/math/blob/da2d6009ac7d89f9f1a7db0aee15b5f29ef4beaa/research/gilbreath-adjacent-beats-gap-two-all-dyadic-bit-precisions.md) confirms that an adjacent pair is cheaper in bits than a pair separated by two, even when the latter has fewer named addresses. Here is an exact reflection of the **signed layer differences**. It pairs cheap and expensive ends of the borrow bank and gives closed values at both ends, rather than just the sign.

At depth \(N=2^k,\ k\ge2\), define \(D_k(z)=\sum_{u<N}\sum_{j,d}(-1)^{d-1}z^{\max(\nu_u(j),\nu_u(j+d))}\), where \(d=1,2\), \(0\le j\le u-d\) and \(\nu_u(j)=v_2\binom uj\). The excess at precision \(2^{b+2}\) of the gap-two bank is \(E_k(b)=[z^b]D_k(z)/(1-z)^2\). The polynomial \(D_k(z)-1\) is reciprocal on indices \(1,\ldots,k-1\), i.e. \([z^j]D_k=[z^{k-j}]D_k\) on those indices. Consequently
\[
 E_k(b)-E_k(k-2-b)=2^k(b+1-k/2),\qquad 0\le b\le k-2.
\]
In particular the **penultimate** gap is \(1+2^{k-1}(k-2)\) bits, although its address difference can be negative. At depth 256 this is exactly 769 bits. The first fully active gap is \(2^{k-1}k\) bits and every subsequent precision bit increases it by \(2^k-1\). At mod 16 the exact gap is \(\big((2k+21)3^{k-4}+39\big)/4\) for \(k\ge3\); it is 33 bits at depth 32. These formulas compare just gaps one and two.

## Why the spectrum reflects

Use \(A_l(z)\) for the unary borrow polynomial through the first \(2^l\) rows and \(V_l(z)\) for paths going from incoming borrow 1 to outgoing borrow 0 in \(l\) bits, with every outgoing borrow weighted by \(z\). Thus \(A_l=(M^l)_{00}\), \(V_l=(M^l)_{10}\) for
\[
 M=\begin{pmatrix}3&z\\1&3z\end{pmatrix}.
\]
The count of odd offsets in even rows through \(2^{l+1}\) rows is \(O_l=zV_l\): the first bit starts a borrow to be cleared by the remaining bits.

On odd rows, even and odd offsets are two copies of the smaller row. On even rows an odd offset has higher valuation than both adjacent even offsets. The overlap difference is therefore \(A_{k-1}-2H_{k-1}+2O_{k-1}-P_k\), where \(H\) counts adjacent overlaps and \(P_k\) is the odd–odd overlap at gap two in even rows. The unary and adjacent recurrences give \(A_l-2H_l=1-3\sum_{i<l}O_i\): at each doubling the unary count is \(3A_{l-1}+O_{l-1}\), and the adjacent one is \(A_{l-1}+H_{l-1}+2O_{l-1}\).

For \(P_k\), the two odd offsets centered at \(2x\) in row \(2(x+y)\), with \(x,y>0\), have valuations \(\nu_{x+y}(x)+1+v_2(x)\) and \(\nu_{x+y}(x)+1+v_2(y)\). Pair them by reflection. Subtracting the larger-valuation count from the two unary counts therefore leaves the minimum; add back two copies of the outside odd endpoints:
\[
 2O_l-P_{l+1}=zQ_l,\quad
 Q_l=2\sum_{1\le v<2^l}z^{v_2(v)}
       +\sum_{\substack{x,y>0\\x+y<2^l}}
               z^{\nu_{x+y}(x)+\min(v_2(x),v_2(y))}.
\]
Splitting \(x,y\) by parity gives \(Q_l=zQ_{l-1}+2A_{l-1}+O_{l-1}\). Both even contributes the first term for the double sum, one odd contributes \(2(A_{l-1}-2^{l-1})\), both odd contributes \(O_{l-1}\); the endpoints contribute \(2^l\) plus their shifted earlier term. Since \(V_l=A_{l-1}+3zV_{l-1}\), this gives
\[
 \frac{D_{l+1}(z)-1}{z}=2V_l(z)-3\sum_{i<l}(1+z^{l-i})V_i(z).
\]
Each \(V_i\) is reciprocal in degree \(i-1\): reverse and complement the bit path, which fixes start 1 and end 0, preserves the number of unchanged flags (weight 3), and replaces its internal outgoing-borrow count \(j\) by \(i-1-j\). Every term on the right is thus reciprocal in degree \(l-1\).

## From reflected layers to reflected bit gaps

For \(P(z)=D_k(z)-1\), the total weight \(P(1)=N-2\): on each full row \(u\ge1\), gap one overlaps exactly one more site than gap two, so \(D_k(1)=N-1\). Put \(p_j=[z^j]P(z)\). Reflection turns \(\sum_jp_j(k-1-b-j)_+\) into \(\sum_jp_j(j-b-1)_+\). The difference with \(\sum_jp_j(b+1-j)_+\) is \((N-2)(b+1-k/2)\) even when some \(p_j\) are negative. Adding the contribution of the isolated constant 1 yields the stated formula. The terminal value follows by adding \(D_k(1)\) to the penultimate value.

For the early mod-16 value, the path counts are \([z^0]V_l=3^{l-1}\) and \([z^1]V_l=(l+7)3^{l-3}\) for \(l\ge2\): the path has either one switch or three, and in the latter case there are \(l-2\) possible placements. Substitution into the reflected formula gives \([z]D_{l+1}=(3+3^{l-1})/2\) and \([z^2]D_{l+1}=((2l-13)3^{l-3}+15)/4\). The weighted prefix \(3+2[z]D+[z^2]D\) gives the claimed answer. Direct popcount enumeration at all depths 4 through 256 checks the reflected coefficients and both closed endpoints.

This is a named-address bank calculation. It doesn't settle the other spacings or establish a law for the signs supplied by consecutive primes. The broader [arbitrary-width digit-state histogram](https://github.com/eliottcassidy2000/math/blob/0ed26c99ad473da83754d5afdf1b82760a12c461/research/heraclitus_gilbreath_arbitrary_width_carry_histogram_digit_dp_20261215.md) and [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) keep the same distinction between an occupied address and the precision assigned to it.
