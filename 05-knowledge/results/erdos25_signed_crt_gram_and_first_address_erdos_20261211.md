# Erdős #25: signed CRT Gram certificates with no coprimality assumption

**PROVED, finite majorant and conditional logarithmic criterion.** A bank of overlapping earlier quotient bans admits a quadratic survivor certificate without imposing any independence or waiting for a common period. Different incidences that produce the same CRT class should be merged *before* charging first addresses. The resulting signed harmonic correction can be evaluated directly or bounded with a remainder weighted by inverse moduli. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. An overlap-aware square

At an actual first owner \(m\), put \(n=a_m+mk\), \(0\le a_m<m,\ k\ge1\); earlier compatible classes forbid individual quotient progressions (see [Chojecki, Proposition 4.2](https://www.ulam.ai/research/erdos25.pdf)). Select any finite bank of individual quotient cylinders \(C_i\) that are contained in the union of those earlier bans. For example, one may include some original bans and some pair intersections. Let \(f_i=1_{C_i}\). For every real vector \(\lambda\),
\[
 1_{\{k\text{ survives}\}}\le P_\lambda(k)^2,\qquad
 P_\lambda=1-\sum_i\lambda_i f_i.
\]
On a survivor every feature is zero, so the majorant is one. No sign constraint on \(\lambda\) is needed.

For normalized Haar measure, let \(u_i=\mu(C_i)\) and \(K_{ij}=\mu(C_i\cap C_j)\). For single cylinders \(C_i=\{a_i\bmod d_i\}\), the pair entry is zero for incompatible residues modulo \(\gcd(d_i,d_j)\), and otherwise is \(1/\operatorname{lcm}(d_i,d_j)\); the same calculation supplies the actual intersection residue. The Haar cost is
\[
 B(\lambda)=1-2u^\top\lambda+\lambda^\top K\lambda .
\]
Its unconstrained minimum is \(1-u^\top K^+u\), with \(K^+\) the Moore–Penrose inverse. Indeed \(u\) is orthogonal to the nullspace of \(K\) (if a feature combination vanishes in \(L^2\), so does its mean), and completion of the square gives the formula. This optimizes only Haar cost; a different \(\lambda\) can do better at a specified physical horizon. The best square gives the exact measure of the complement of the chosen bank iff the bank's union indicator belongs to the span of the features: the square already equals one off the union, and for equality it must vanish on the union.

If collisions are worth computing, form the **signed** expansion
\[
 P_\lambda^2=c_0+\sum_{\eta}c_\eta 1_{\{k\equiv r_\eta\bmod d_\eta\}},
       \qquad 1\le r_\eta\le d_\eta.
\]
Combine equal CRT classes and delete zero coefficients; period one can be folded into \(c_0\). Pair incompatibilities are dropped, not replaced by positive overlap estimates. This is the analogue of a small Selberg square for non-product data. It differs from the [activation collision test](erdos25_activation_collision_capacity_erdos_20261211.md): here features are earlier exclusions of *one* actual owner's quotient, and the signed remainder of the square matters.

## 2. The first-address remainder, including the actual shift

For \(0\le\rho<1\) write \(H_Y^\rho=\sum_{1\le k\le Y}1/(k+\rho)\) (integer \(Y\)). For one progression \(r\bmod d\), set
\[
 S_{d,r}^\rho(Y)=\sum_{\substack{1\le k\le Y\\k\equiv r\bmod d}}\frac1{k+\rho}.
\]
Then
\[
 S_{d,r}^\rho(Y)
 =\frac{H_Y^\rho}{d}
 +\frac{1_{r\le Y}}{r+\rho}-\frac{H_{\min(d,Y)}^\rho}{d}
 +E_{d,r}^\rho(Y),\qquad |E_{d,r}^\rho(Y)|\le 1/d. \tag{1}
\]
For \(Y\le d\) the error vanishes. For a full later block \((jd,(j+1)d]\), \(j\ge1\), the one progression term and the normalized average both lie between \(1/((j+1)d+\rho)\) and \(1/(jd+\rho)\). The absolute error of all full later blocks through \(jd\) is at most \(1/d-1/(jd)\) by telescoping the weaker ranges with \(\rho=0\) in that difference bound. The last partial block contributes discrepancy at most \(1/(jd)\): both nonnegative contributions are bounded by it. This proves (1). The full-block errors are absolutely summable; hence the discrepancy tends to a finite constant when \(d,r,\rho\) are fixed, with remaining error at most \(4/Y\) once \(Y\ge d\). For that last bound, complete the current block at cost at most \(1/(\lfloor Y/d\rfloor d)\) and then sum the remaining block ranges.

Put \(\rho=a_m/m\), \(Y=\lfloor (X-a_m)/m\rfloor\). Empty ranges contribute zero. Multiplying (1) by the *signed* coefficients gives the following certified harmonic bound at owner \(m\):
\[
 H_{E_m}(X)\le\frac{B(\lambda)H_Y^\rho+
                  A_\lambda^\rho(Y)+D_\lambda(Y)}{m},
\]
where
\[
 A_\lambda^\rho(Y)=\sum_\eta c_\eta
       \left(\frac{1_{r_\eta\le Y}}{r_\eta+\rho}
                    -\frac{H_{\min(d_\eta,Y)}^\rho}{d_\eta}\right),
 \qquad
 D_\lambda(Y)=\sum_{\eta:d_\eta<Y}\frac{|c_\eta|}{d_\eta}.
\]
One can compute \(S_{d,r}^\rho(Y)\) exactly for the largest remainder terms rather than applying \(D_\lambda\) to them. This is a period-independent signed first-address charge plus inverse-modulus error, not a bound in terms of a common CRT period or the total number of feature pairs.

## 3. Global criterion and exact hostile fixture

Choose finite banks and coefficient vectors for each owner. Suppose \(\sum_m B_m/m<\infty\) and the sum of \((A_{\lambda_m}^{a_m/m}(Y_m)+D_{\lambda_m}(Y_m))_+/m\) over actual nonempty horizons \(Y_m\ge1\) is \(o(\log X)\). Then the logarithmic density of the activated union is its unactivated Haar measure. Indeed the preceding inequality bounds the harmonic mass of every owner tail by \((1+\log X)\sum_{m>M}B_m/m+o(\log X)\). The finite prefix has its periodic Haar measure, and \(M\to\infty\) finishes. There is no assertion that all systems admit these choices.

Consider the genuine finite schedule \(42,110,195,1001\), all with residue zero. At \(m=1001=7\cdot11\cdot13\), the earlier quotient bans have periods \(6,10,15\), respectively. All are noncoprime in pairs; their three different pair intersections and the triple intersection are the *same* class \(0\bmod30\). With those three individual features the best Haar square has \(\lambda=(9,7,3)/11\) and \(B=43/55\): after multiplying \(K\) by 30 the diagonal is \((5,3,2)\), off-diagonal entries are one, and the mean vector multiplied by 30 is \((5,3,2)\). This is strictly above actual width \(11/15\). With only **one further feature**, the class modulo 30, the square is exact:
\[
 P=1-1_{6\mid k}-1_{10\mid k}-1_{15\mid k}+2\,1_{30\mid k}
\]
equals the survivor indicator: a hit meets exactly one ban or all three. In particular all cancellation is retained before assigning any boundary cost. The next problem is to identify small intersection banks with uniformly controlled first addresses in genuinely large crossing cores. Minimizing only the Haar square does not establish that control.
