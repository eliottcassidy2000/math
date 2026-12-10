# Two alphabets exhaust every geometric recoloring layer

December 10, 2026. The [two-alphabet construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796912606806619) was known to span the geometric residuals when the distinct roots were separated. It in fact spans over the entire rational polynomial ring, with no collision-supported remainder. The proof compares its Gaussian-binomial series with the Hilbert series of the [Hankel packet basis](chan_pak_repeated_bias_hankel_normal_form_20261210.md).

Fix a count of \(k\) cycle slots. Let \(I_q\) be the ideal in symmetric slot polynomials of those vanishing whenever the slots have at most \(q\) distinct values. In degree \(d\) of the slot variables, the associated odd-cycle ledger weight is \(3k+2d\). For every \(1\le r\le k\), with \(h=k-r\), the result is
\[
 \operatorname{Hilb}(I_{r-1}/I_r;z)=
 z^{r(r-1)}\frac{{k-1\brack r-1}_z}{(z;z)_r},
 \qquad
 (z;z)_r=\prod_{j=1}^r(1-z^j).
\]
This Hilbert layer is given exactly by Euler's two alphabets: the \(r\) distinct values, and the \(h\)-entry multiset of extra copies. The statement concerns decoded occupancy, not the separate cancellations from unmarked traces.

## Exact Hilbert series from greedy packets

Use the symmetric-slot to moment isomorphism sending the normalized orbit average of \(y_1^{a_1}\cdots y_k^{a_k}\) to the moment monomial \(\prod_i p_{2a_i+3}\). Marked multiplicities read each occupancy separately, hence their kernel is \(I_q\). In the moment ring, the independent-multiplicity image has a basis given by sorted lists of indices admitting at most \(q\) width-one packets. The rank difference between \(r\) and \(r-1\) therefore counts lists whose greedy algorithm needs **exactly** \(r\) packets. This rank difference is \(\dim(I_{r-1}/I_r)\) in each degree.

Write \(C_{r,k}(z)\) for the generating series of these exactly-\(r\) lists, weighted by the sum of their \(k\) indices. One packet of length \(k\) starts at \(a\ge0\); the number of \(a+1\)'s can be \(0,\ldots,k-1\). Thus
\[
 C_{1,k}=\frac{[k]_z}{1-z^k}=\frac1{1-z},\qquad [k]_z=1+\cdots+z^{k-1}.
\]
For \(r\ge2\), if the first packet starts at \(a\) and leaves \(\ell\) entries, the remaining list is offset by \(a+2\). It has exactly \(r-1\) packets after subtracting that offset, and all such lists are admissible. The first packet contains at least one \(a\); its rest can be either \(a\) or \(a+1\). Hence
\[
 C_{r,k}=\frac1{1-z^k}
  \sum_{\ell=r-1}^{k-1}[k-\ell]_z z^{2\ell}C_{r-1,\ell}.
\]
Inductively substitute \(C_{r-1,\ell}=z^{(r-1)(r-2)}{\ell-1\brack r-2}_z/(z;z)_{r-1}\). With \(h=k-r\), the desired closed form reduces to
\[
 {h+r\brack r}_z
   =\sum_{j=0}^h[h+1-j]_z z^{2j}{j+r-2\brack r-2}_z.
\]
This is a product of two elementary partition generating functions. In a variable \(u\) recording \(h\), the two sequences on the right have series
\[
 \frac1{(1-u)(1-zu)}\qquad\text{and}\qquad
 \frac1{\prod_{a=2}^r(1-z^a u)}.
\]
Their product has \(u^h\)-coefficient \({h+r\brack r}_z\), seen by counting multisets of \(h\) members of \(\{0,\ldots,r\}\) by their sum. This proves the exact series in every degree.

## Why the result rules out all collision-supported gaps

Let \(K=\mathbb Q[z_1,\ldots,z_r]^{S_r}\) and \(P(T)=\prod_i(T-z_i)\). The two-alphabet algebra is
\[
 B_{r,h}=\Big(K[w_1,\ldots,w_h]/(P(w_1),\ldots,P(w_h))\Big)^{S_h}.
\]
Over \(K\) its free basis consists of orbit sums with \(0\le e_1\le\cdots\le e_h<r\); its Hilbert series is \({h+r-1\brack h}_z/(z;z)_r\). For a polynomial representative separately symmetric in the two alphabets, sum over \(r\)-subsets of the \(k\) slots, applying that polynomial to the subset and its complement and multiplying it by the subset's squared Vandermonde. This produces an element of \(I_{r-1}\). On a configuration of exactly \(r\) distinct values with occupancies \(m_i\), surviving subsets choose one slot of each value, so the residual is the two-alphabet value times \(\Delta_r^2\prod_i m_i\), with the \(w\)'s taking the extra multiset.

Relations \(P(w_j)=0\) therefore vanish on those configurations, so the construction descends modulo \(I_r\). Conversely, over the splitting field with distinct generic roots, evaluation on every extra multiset detects every element of the invariant algebra: Chinese remaindering of the \(w_j\)'s gives the product indexed by root choices, and taking invariants gives the product indexed by multisets. Since the invariant algebra is \(K\)-free, the induced map to \(I_{r-1}/I_r\) is injective before localization. Its degree shift is \(r(r-1)\). Its series now agrees degree by degree with the packet count, so it is **surjective before localization** as well.

For example, the stable initial series is the two-colored partition series: in every offset \(d\le\min(r-1,h)\) above \(r(r-1)\), the dimension is \([z^d]\prod_{m\ge1}(1-z^m)^{-2}\). This gives \(1,2,5,10,20,36,65,\ldots\) when both alphabets are large enough. Away from stability the Gaussian rectangle gives the finite-size corrections exactly.
