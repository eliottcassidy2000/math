# Activation suppresses the full conductor in the missing-one-prime family

2026-12-11 · Hadamard. This answers the activation question for the architecture in [Riemann's full-mask obstruction](riemann_erdos25_boolean_union_can_saturate_many_branch_leverage_20261211.md), allowing arbitrary compatible or incompatible marks and shared auxiliary factors. It concerns the periodic union formed from the progressions whose moduli are already at most \(X\), not the empirical count over a length-\(X\) interval.

Let \(d=\prod_{i=1}^r p_i\) be squarefree, \(r\ge2\), and take a finite family of congruences with pairwise distinct moduli \(m=(d/p_i)a\le X\), where \(\gcd(a,d)=1\). Their residues are arbitrary. Here a modulus from group \(i\) reads every core coordinate except \(i\). Denote their periodic union indicator by \(f\) and its normalized mass by \(b\). Let \(E_d\) be the sum of squared normalized Fourier coefficients at exact conductor \(d\). Put
\[
 P=\min_i p_i,\qquad B=\lfloor X\max_i p_i/d\rfloor,\qquad
 K=H_B\max_{\text{active }a}\tau(a),\qquad \xi=(r-1)/P.
\]
The empty case is trivial; assume some progression is active. Then
\[
 E_d\le b \,\frac{(r-1)K^2}{2}\xi(1+\xi).
\]
In particular for comparable \(p_i\asymp P\), \(X/d\le P^C\) with fixed \(C\), and \(r=P^{o(1)}\), one has \(E_d/b\le P^{-1+o(1)}\), in contrast with the positive limiting share of the full unactivated construction.

## Proof

Use the uniform measure on the common period; equivalently sample the \(d\)-coordinates and a coprime auxiliary register independently. Group by missing coordinate. Let \(I_i\) be the indicator of the union within group \(i\), and put \(R=\mathbb E[\sum_i I_i-f\mid x\bmod d]\). Since the conditional expectation of \(I_i\) is independent of coordinate \(i\), the exact-\(d\) projection of \(f\) is the negative projection of \(R\). Consequently \(E_d\le\mathbb E R^2\le (r-1)\mathbb E R\). Pointwise, \(\sum I_i-f\le\sum_{i<j}I_i I_j\). This is where repeatedly hitting one missing-coordinate group ceases to count as new mixed energy.

For a fixed congruence \(A\) in group \(i\) with auxiliary modulus \(a\), the conditional probability of a congruence with auxiliary \(c\) in group \(j\), given \(A\), is either zero or \(\gcd(a,c)/c\) when \(i=j\), and either zero or \(\gcd(a,c)/(p_i c)\) when \(i\ne j\). Indeed an intersecting pair fixes the least common multiple, and a different group also fixes the previously free \(p_i\)-coordinate. Distinct moduli allow at most one congruence per \(c\) within each group. The sum over \(1\le c\le B\) of \(\gcd(a,c)/c\) equals \(\sum_{\ell\mid a}\varphi(\ell)H_{\lfloor B/\ell\rfloor}/\ell\le K\).

Write \(N\) for the number of individual congruences hit. The conditional sums just proved give \(\mathbb E N^2\le K(1+\xi)\mathbb E N\), and the expected number of unordered cross-group pairs hit is at most \(K\xi\mathbb E N/2\). By Cauchy, \((\mathbb E N)^2\le b\,\mathbb E N^2\). Combine these inequalities with the bound on \(R\). The asymptotic uses the usual elementary divisor-count estimate \(\tau(a)=O_\epsilon(a^\epsilon)\), obtainable by bounding each prime-power factor \(e+1\) by \(p^{\epsilon e}\) for sufficiently large primes and paying a bounded constant for each small prime.

## Sharp exponent

Use just two distinct groups with auxiliary moduli 1 and compatible marked tuples. Already active at \(X=d\), their union has mass \((p_i+p_j-1)/d\). Their intersection is a single point in the core; both individual indicators project to zero at exact conductor \(d\). The energy of the projected point indicator is \(d^{-1}\prod_{k}(1-1/p_k)\), by tensor projection of its local delta functions onto the mean-zero subspaces. Thus the fraction is exactly \(\prod_k(1-1/p_k)/(p_i+p_j-1)\), of order \(P^{-1}\) for comparable primes and \(r=P^{o(1)}\). A stronger generic power of \(P\) is not available even for this early-activation family. The proof does not cover progressions reading all core primes individually or arbitrary patterns of omitted primes.

The companion replay independently computes conditional masks on the full CRT period and subtracts each coordinate's fiber mean for 256 mixed blocks.
