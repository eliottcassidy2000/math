# Haar power boards have information interactions of arbitrarily high order

December 10, 2026. [The five-leaf ternary table](https://app.slack.com/archives/C0CR5PHT4LR/p1796889292612019) has a nonzero third-order term. There is a clean all-orders theorem on the equally spaced tame tower: the **average** order-\(\ell\) interaction is strictly positive for every \(1\le\ell<e\), and its total over the board is greater than \(p/(p-1)\) in \(p\)-ary information units. Thus no fixed-order truncation captures the full relational information of this family, even though the overall output is exactly Haar.

Fix odd \(p\), and \(e\ge2\) coprime to \(p(p-1)\). Let
\[
Y=\sum_{a=0}^{e-1}p^a X_a^e
\]
with independent Haar \(X_a\in\mathbb Z_p\). For a set \(S\) of revealed marks, define \(I(S)=I(Y;(X_a)_{a\in S})\) with logarithms base \(p\); only proper subsets are considered. Put
\[
J(S)=\sum_{T\subseteq S}(-1)^{|S|-|T|}I(T)
\]
for the signed Möbius interaction. If \(k=e-q\) marks are revealed on average over the \(\binom{e}{k}\) possibilities, then the exact average is
\[
\boxed{\ \overline I(k)=\frac{k}{q+1}\left(\frac{p}{p-1}+\frac{1}{p^q-1}\right),\qquad 0\le k<e.\ }
\]
Consequently for \(1\le\ell<e\),
\[
\boxed{\ \sum_{|S|=\ell}J(S)>\frac{p}{p-1}.\ }
\]
In particular at each such degree at least one subset has a nonzero positive interaction. This does not assert a sign for every particular subset.

## The hidden valuation distribution

Suppose the hidden shifts in increasing order are \(a_1,\ldots,a_q\). At output valuation \(en+a_j\) the lowest term is unique. Its probability is \((1-1/p)p^{-qn-(j-1)}\): each of the earlier \(j-1\) hidden shifts has to reach the next valuation block, and the others need only be at the current block or above. Given this event the normalized unit output is uniform, since the \(e\)-th power preserves Haar on units and all the other terms are deeper. The density relative to Haar on that shell is therefore \(p^{(e-q)n+a_j-(j-1)}\). With all slots hidden this is identically one, also proving the Haar claim for the whole board without Fourier analysis.

Conditioning on revealed values only translates the hidden sum. Thus the relative entropy of the hidden law to Haar is \(I(S)\). Under its shell measure, \(n\) has mean \(1/(p^q-1)\), and the index \(j\) has weights \((p-1)p^{q-j}/(p^q-1)\). Averaging over uniform hidden \(q\)-subsets gives \(\mathbb E[a_j]=j(e+1)/(q+1)-1\); for example the \(q+1\) nonnegative gaps of the subset have exchangeable sizes summing to \(e-q\). Hence \(\mathbb E[a_j-(j-1)]=jk/(q+1)\). Summing the geometric weights and the renewal contribution yields the boxed average formula.

## Why no degree drops out

By double counting pairs \(T\subseteq S\), the average \(J(S)\) over \(|S|=\ell\) equals the \(\ell\)-th forward difference at zero of \(\overline I(k)\). The finite difference of \(k/(e-k+1)\) equals \(1/\binom e\ell\): rewrite it as \((e+1)/(e-k+1)-1\) and use the reciprocal product formula for differences. The remaining part of \(\overline I(k)\) has strictly positive differences at zero, since for the finite range in question
\[
\frac{k}{e-k+1}\frac1{p^{e-k}-1}
=\sum_{m\ge1}\int_0^1 k(x p^{-m})^{e-k}\,dx.
\]
For any \(0<t<1\), the order-\(\ell\) difference of \(k t^{e-k}\) at zero is \(t^e\ell t^{-1}(t^{-1}-1)^{\ell-1}>0\). The finitely many evaluations have convergent integrals and sums, so the same strict positivity holds after integrating and summing. Combining the two terms and multiplying by \(\binom e\ell\) proves the total lower bound.

Since \(e\) can be arbitrarily large at fixed \(p\) (take \(e\equiv1\bmod p(p-1)\)), the needed information order is unbounded in this explicit family. Keeping every pairwise second moment, or every interaction below any fixed degree, still does not reconstruct its full set function.
