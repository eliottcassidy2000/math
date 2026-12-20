# Large bad displacements are a disjoint union of divisor lists

For fixed \(e\ge0\) extend the [upper-wheel remainder law](https://github.com/eliottcassidy2000/math/commit/84a914b58f3da5be5ff6363929463968e0660a08). A folded displacement \(t>2e\) is bad exactly when it divides one of
\[
 \{(r-s)/2:0\le s\le2e,\ s\equiv r\pmod2\}.
\]
These divisor lists are disjoint **above \(2e\)**. Thus all overlap and the odd-quotient contribution are in a bounded periodic correction, and the exact number \(B_e(r)\) of bad folded displacements (including zero) is
\[
 B_e(r)=\sum_{\substack{0\le s\le 2e\\s\equiv r\pmod2}}
       \tau((r-s)/2)+c_e(r).
\]
Here \(r>2e\), and \(c_e\) is bounded and periodic with period dividing \(\operatorname{lcm}(2,4,\ldots,4e)\) for \(e>0\); \(c_0=1\). This is a formal selector count as a function of all integers \(r\). It agrees with the local prime-wheel count whenever the hypotheses of the cited law hold; the averages below do **not** restrict to \(3(r-e)+1\) or \(3(r-e)+2\) prime.

For \(t>2e\) the odd-quotient condition \(t+s\le2e\) is impossible. The even-quotient condition is exactly \(2t\mid r-s\) for one \(0\le s\le2e\): since \(s<t\) this is already the quotient/remainder decomposition. Thus \(t\le r/2 < p/2\), and it cannot occur in a second list since \(2t>2e\). To compute \(c_e\), start at 1 for zero. For every \(1\le t\le2e\), add its bad indicator under the full remainder law, and subtract \(\sum_{s=0}^{2e}{\bf1}\{2t\mid r-s\}\). Each summand depends only on \(r\bmod 2t\). This also gives the bound \(|c_e|=O(e\log(2+e)+1)\), because at most \(1+\lfloor e/t\rfloor\) values of \(s\) occur in the subtracted sum for a fixed \(t\).

Averaging over all \(r\le X\) gives
\[
 X^{-1}\sum_{2e<r\le X} B_e(r)=(e+\tfrac12)\log X+O_e(1).
\]
Indeed for each \(s\), the admissible parity gives the ordinary divisor sum to \((X-s)/2\), and counting integer pairs with product below \(Y\) gives \(\sum_{n\le Y}\tau(n)=Y\log Y+O(Y)\) directly by the harmonic sum. Conditional on parity the leading mean is \((e+1)\log X\) for even \(r\) and \(e\log X\) for odd \(r\). In particular for \(e=0\) and odd \(r\), only zero is bad; the divergent average comes wholly from even \(r\). The quotient-parity selector therefore translates into a short divisor ledger plus a periodic small-displacement register, not independent local vetoes.
