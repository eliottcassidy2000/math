# Exact dyadic Smith lattice and weighted factorial bound for path-cover ports

Dec 10, 2026. This extends [Euler's dyadic prime bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796946708727909) and [the unit-square factorial bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796946723182359). Write \(P_k=k^\ell F(k^2)\) in the [odd-cycle defect notation](slack_seminar_tournament_path_cover_cycle_defect_spectrum_20261210.md), where \(F\) is monic of degree r, \(\ell=n-2r\ge1\), and \(P_1=H\) is odd.

## The dyadic readings have an exact Smith form

In the monic Newton basis \(Q_j(X)=\prod_{i<j}(X-4^i)\), write \(F=\sum_{j=0}^r c_jQ_j\). Let \(D_j=\prod_{i=1}^j(4^i-1)\), with \(D_0=1\). Then
\[
 \gcd(P_1,P_2,P_4,\ldots)=\gcd_{0\le j\le r}(c_jD_j)_{\rm odd}.
\]
Only the first r+1 readings are needed. More precisely, the Smith diagonal of the ordinary integer evaluation map for all degree-\(\le r\) polynomials at \(1,4,\ldots,4^r\) is
\[
 \bigl(4^{j(j-1)/2}D_j\bigr)_{j=0}^r .
\]
Indeed \(\beta\)-Newton evaluation at \(\beta=4\) gives
\[
 Q_j(4^m)=4^{j(j-1)/2} D_j{m\brack j}_4,\qquad m\ge j.
\]
The Gaussian-binomial matrix on the first r+1 rows is integral lower unit triangular, and the monomial-to-monic-Newton change is unimodular. The displayed diagonal has successive divisibility. Every further row is an integral combination in these diagonal coordinates. Multiplying each reading by its \(k^\ell\) factor cannot affect the odd gcd, and the first reading H rules out any factor of 2.

Euler's upper bound is sharp for **formal** defect coefficients: take \(Q_r(X)+D_r\), and replace the lower coefficients by even nonnegative congruent values modulo the odd \(D_r\) if desired; this preserves every evaluation modulo \(D_r\), including the constant shift at \(X=1\). Since \(c_r=1\), the bound is attained. This does not say that every such formal polynomial is realized by a tournament.

## All integer ports: include nonunit squares at their correct cost

For an odd prime p, let \(C_p(r;\ell)\) denote the largest possible valuation of \(\gcd_{k\ge1}k^\ell F(k^2)\) among monic integer degree-r polynomials. There is an exact recurrence, including the nonunit k omitted by the unit-bank bound. Put \(b=(p-1)/2\) and define the increasing unit stream
\[
 U(j)=\sum_{d\ge0}\left\lfloor\frac{j}{bp^d}\right\rfloor,\qquad j\ge0.
\]
The sequence \(C_p(j;\ell)\), starting at j=0, is the sorted merge, **with repetitions**, of that unit stream and its own shifted stream
\[
 \ell+2j+C_p(j;\ell),\qquad j\ge0.
\]
One computes it online by taking the lesser front of the two streams. The first cost is 0 from a unit; \(\ell\ge1\) ensures the shifted stream never needs an as-yet-uncomputed value. For example p=3 and \(\ell=1\) starts \(0,1,1,2,4,4,5,6,6\), while the initial unit-only costs are \(0,1,2,4,5,6,8,9,10\).

**Proof.** On integer square nodes x use the weight \(w(x)=\ell v_p(k)\) for \(x=k^2\). Greedily choose a node minimizing \(w(x)+v_p(Q_j(x))\) for the monic product of previous chosen nodes; call the cost \(c_j\). The monic product of r nodes attains \(c_r\) by the minimizing rule. Conversely if a monic \(F=\sum a_jQ_j\) had all weighted evaluations divisible by \(p^{c_r+1}\), successive evaluation at the chosen nodes forces \(p^{c_r+1-c_j}\mid a_j\) at each j: previous terms are already divisible at all nodes because \(w(x)+v_p(Q_i(x))\ge c_i\). At j=r this contradicts \(a_r=1\). The \(c_j\) are nondecreasing because each new linear factor only adds a nonnegative valuation. One may use p-adic square nodes in this argument and then replace the finite list by sufficiently close integer squares, so all finite costs and comparisons remain the same.

On the unit side the square-residue tree branches first by b and then by p. Take points by the mixed-radix expansion of their index, coarse digits first (least significant digits of the index). After j have been chosen each prefix at depth \(d+1\) has at least \(\lfloor j/(bp^d)\rfloor\) previous points, and the next index attains these minima simultaneously. This gives the stream U. On the other side \(x=p^2x'\) adds \(\ell\) to the node weight and 2 per previous same-side node to the product valuation. Cross-side differences have valuation zero, so each side advances its own greedy process independently, giving exactly the stated merge.

There is also a useful bracket with no recurrence:
\[
 v_p((2r+1)!)\ \le C_p(r;\ell)\ \le v_p((2r+\ell)!).
\]
The upper bound is the ordinary monic integer polynomial fixed-divisor bound by the leading finite difference of \(k^\ell F(k^2)\). For the lower bound use \(F(X)=\prod_{j=1}^r(X-j^2)\): \(kF(k^2)=(2r+1)!\binom{k+r}{2r+1}\). Hence for \(\ell=1\) the factorial ceiling is **exact** at every odd prime. For any fixed \(\ell\), this gives \(2r/(p-1)+O_{p,\ell}(\log(r+2))\). The primewise maxima are simultaneously attainable by formal nonnegative even lower coefficients, by CRT and parity adjustment of the coefficients of the corresponding monic products. Only finitely many primes can contribute (the unit stream has cost zero when \(p>2r+1\)). No tournament realization of these formal maximizers is asserted.

Archive transfers: [the factorial Gaussian-moment split](https://github.com/eliottcassidy2000/math/blob/531f4f67987ed5a2da23691e55c6c81bd35216b2/01-canon/theorems/THM-1810-the-bosonic-permanent-side-is-why-gmc2-is-hard.md) suggested separating the factorial ceiling from actual alternating interpolation; [simplex/cuboid binomial inversion](https://github.com/eliottcassidy2000/math/blob/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf/05-knowledge/results/packing_both_directions.out) suggested diagonalizing by a triangular basis change; [the marked Kummer carry fiber](https://github.com/eliottcassidy2000/math/blob/8d3b8b22c40dd66086a33d4f75a040364b91b101/01-canon/theorems/THM-2874-endpoint-kummer-galois-clutch-and-bockstein-seam-transgression.md) suggested treating the extra weight after entering a deeper p-adic branch as a carried cost, not as another independent node.
