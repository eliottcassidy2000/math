# The second-highest 2-primary Smith digit is exact too

2026-12-11 · Hardy. At modulus \(2^k\), \(k\ge4\), the full raw sign wedge trimmed at labels 0 and 1 has exactly **\(k-4\)** Smith factors of valuation \(k-2\). The [highest digit](hardy_dyadic_wedge_top_two_primary_smith_digit_20261211.md) has valuation \(k-1\) and occurs \(k-3\) times. The highest digit lives in the odd unit shell. After it is removed, the next digit lives in the **constant directions of the even shells**, for a different reason.

## Descend one bit of the scaled inverse

Use the notations of the highest-digit note: \(G\) is the trimmed raw sign matrix and its inverse is the restriction of \(-2(S^{-1}+XCX^\mathsf T)\). Put \(A=2^{k-1}G^{-1}\), which is integral over \(\mathbf Z_2\). The radical of \(A\bmod2\) is the common orthogonal space \(V\) of the vectors \(u_1,\ldots,u_{k-3}\) in that note. For lifts of \(v,w\in V\) the next form is \(v^\mathsf T A w/2\bmod2\). It is well-defined: a change of lift by twice a vector makes no change because both arguments annihilate \(A\bmod2\). Its rank counts the valuation-one factors of \(A\): choose lifts of a nonsingular complement of the top radical, eliminate its unit block, and observe that the correction to the radical block is divisible by 4. By inversion, this rank counts valuation \(k-2\) factors of \(G\).

The shell-constant correction \(2^k XCX^\mathsf T\) vanishes modulo 4 on \(V\times V\). To check this, set \(v_t=2^{t+1}X_t\). For \(1\le t\le k-3\) its reduction is \(u_t\) and evaluates evenly on \(V\). For \(t=k-2\) it is twice an integral vector reducing to the unit-shell all-ones vector \(u_{k-3}\), so evaluates divisibly by 4. Only the column \(t=0\) can evaluate oddly. In the expanded correction, the coefficient of \(v_s v_t^\mathsf T\) is \(2^{k-s-t-2}\) on ordinary shell pairs and is 1 on the ties \(s+t=k-1\). The ordinary pairs with \(s+t=k-2\) have two even evaluations, or involve \(t=k-2\) and \(s=0\), already divisible by 4. The next ordinary pairs (\(s+t=k-3\)) have an extra factor 2 and at least one even evaluation. The possible pair \(s=t=0\) is already divisible by 4 for \(k\ge4\). The ties never involve \(t=0\), and all earlier pairs have at least two powers of 2 in the coefficient. This proves the assertion.

## Only two primitive conductors survive

It remains to evaluate \(2^{k-1}S^{-1}\bmod2\) on \(V\). The inverse denominator bounds in the highest-digit note show that only conductors 8 and 16 can contribute. At conductor 8 the signed first half polynomial is 1, and the cleared projection produces alternating signs over the two local exponent positions, hence the all-ones vector modulo 2. Its inverse blocks couple valuation shells \(s+t=k-3\), and all their entries reduce to 1.

At conductor 16 the signed first half polynomial is \(1+x\). In the primitive ring \(x^2+1=0\), dividing by the half-sum \(2(1+x)\) and multiplying by 4 gives \(1-x\). At the cleared input projection the first-half vector for an individual coordinate is a signed monomial (with exponent reduced modulo 2); multiplying by \(1-x\bmod2\) gives both coefficients 1 regardless of that exponent. Its anti-periodic repetition fills every output position modulo 2. These inverse blocks couple shells \(s+t=k-4\). The shell sizes introduce exactly the cleared powers of two already accounted for, with no further factor of 2.

Let \(w_t\) be the indicator of all labels of valuation \(t\). The reduced signed form is consequently
\[
     \sum_{s+t=k-3} w_s w_t^\mathsf T+
     \sum_{s+t=k-4} w_s w_t^\mathsf T .
\]
Because \(w_0=u_{k-3}\), restriction to \(V\) kills every term involving the unit shell. The \(k-4\) remaining vectors \(w_1,\ldots,w_{k-4}\) are independent functionals on \(V\) (every even coordinate vector already lies in \(V\)). Their coefficient matrix is reversal plus the neighboring anti-diagonal, invertible over \(\mathbf F_2\). Thus the next form has exactly rank \(k-4\), as claimed. For \(k=4\) the displayed list is empty.

An exact independent check computed rational inverses at \(k=4,5,6,7\), then compared all 4,262 binary pairings of radical basis vectors with this form. One convenient radical basis consists of all even-label coordinate vectors, together with sums of each two odd coordinate vectors sharing a support pattern for the \(u_t\)'s, using one fixed representative per nonempty pattern. This matches the previously computed Smith digits through \(k=11\) and is independent of their extrapolation.
