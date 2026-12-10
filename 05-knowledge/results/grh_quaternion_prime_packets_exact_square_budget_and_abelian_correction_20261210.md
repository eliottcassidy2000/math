# Quaternion prime packets: sharp square budgets and an abelian correction

**Status.** An exact optimization of a nonabelian prime-power cost, and an explicit correction estimated using only the abelian quotient. This does **not** prove the remaining degree-two or higher critical-line bounds. First overnight checkpoint; it develops the square-cost and fixed nonabelian branches of the [overnight handoff](grh_overnight_deficit_only_nonabelian_handoff_20261209.md).

## An exact square-price law over \(Q_8^k\)

For \(G=Q_8^k\), let \(w\) be a nonnegative class function with character expansion \(w=\sum_\rho c_\rho\chi_\rho\), normalized by \(c_{\rm triv}=1\). Require \(c_\rho\ge\eta\dim\rho\) on nontrivial channels, \(0\le\eta\le1\). Put
\[
 s_m(w)=\frac1{|G|}\sum_{g\in G}w(g^m).
\]
Then
\[
 \boxed{\min s_2(w)=(1-\eta)2^{-k}+\eta\,2^k.}
\]
One minimizing weight is
\[
 w_\eta(g_1,\ldots,g_k)
 =(1-\eta)\prod_{i=1}^k(1+\theta(g_i)/2)
       +\eta\,8^k\,\mathbf1_{g=e},
\]
where \(\theta\) is the two-dimensional character of \(Q_8\), with values \(2,-2,0\) at \(1,-1,\) and all noncentral elements. In particular the first factor is pointwise nonnegative, and all the character floors hold by the regular character identity. For positive \(\eta\), no irreducible zero detector is omitted.

**Proof.** Write the center as \(Z=\{\pm1\}^k\). For a nonnegative weight with nonnegative character coefficients, its uniform average on \(Z\) is at least \(c_{\rm triv}\): restriction of each tensor-product character to \(Z\) is its dimension times a sign character of \(Z\), either averaging zero or giving a positive contribution. Each \(g_i^2\) is \(1\) with probability \(1/4\) and \(-1\) with probability \(3/4\). Thus every center point has mass at least \(4^{-k}\) under the square map. Consequently
\[
 s_2(w)\ \ge\ 4^{-k}\sum_{z\in Z}w(z)\ \ge\ 2^{-k}c_{\rm triv}.
\]
The first term of the displayed optimizer before mixing is supported at the all-plus center point when restricted to \(Z\), giving equality at \(\eta=0\). For general \(\eta\), subtract \(\eta\) times the regular character. The residual coefficients remain nonnegative, and the residual values do too: away from the identity nothing changes, while the value there is the sum of its new coefficients times dimension. Its trivial coefficient is \(1-\eta\). The regular-character square budget is the number \(2^k\) of elements squaring to the identity, proving the claimed optimum.

The square cost also bounds the coefficient of the all-quaternionic tensor channel \(\rho_*=\theta^{\otimes k}\): its contribution to the central Fourier coefficient of parity in all coordinates is \(2^kc_{\rho_*}\). That coefficient is bounded by the mean central value \(A_\emptyset\) of the nonnegative function. Thus \(s_2(w)\ge 2^{-k}A_\emptyset\ge c_{\rho_*}\). The displayed family attains equality: its square budget is exactly the coefficient of this hardest marked channel. There is no gain by reducing the budget if its detection amplitude is reduced by the same factor.

## A uniform description of all prime-power rows

For this minimizing weight, put \(U=(1-\eta)2^k+\eta8^k=w_\eta(e)\). For any \(g\in G\),
\[
 w_\eta(g^m)=
 \begin{cases}
   w_\eta(g),&m\ \text{odd},\\
   U\,\mathbf1_{g\in Z},&m\equiv2\pmod4,\\
   U,&m\equiv0\pmod4.
 \end{cases}
\]
Indeed odd powers preserve the conjugacy class in \(Q_8\); a square is all-plus exactly when every factor is central; fourth powers are all-plus. In particular \(s_3=1,\ s_4=U,\ s_2=U/4^k\). The optimal packet's square term depends **only** on whether Frobenius is trivial in the elementary abelian quotient \(G/Z\), even though the prime term is fully nonabelian.

For a fixed Galois extension of \(\mathbb Q\) with this group, let
\[
 R_m(x)=\sum_{\substack{p^m\le x\\p\ {\rm unramified}}}
       w_\eta(\mathrm{Frob}_p^m)(1-p^m/x)\log p.
\]
The verified **Dirichlet** critical-line estimate in the abelian quotient suffices for
\[
 R_m(x)=\frac{m}{m+1}s_m x^{1/m}+
             O_{K,\eta,m}(x^{1/(2m)}\log^2 x)
 \quad(m\ \text{even}).
\]
Indeed the prime log sum in the central case is an average of Dirichlet log sums, and partial summation against \(1-(p/x^{1/m})^m\) gives the coefficient \(m/(m+1)\). The omitted finite primes contribute bounded quantities. Independently, the prime ideal theorem / Chebotarev PNT gives \(R_3(x)=\tfrac34 x^{1/3}+o(x^{1/3})\); an elementary Chebyshev sum bounds all \(m\ge4\) together by \(O_{K,\eta}(x^{1/4})\) for large \(x\). Hence the entire prime-power correction above level one is
\[
 \sum_{m\ge2}R_m(x)=\frac23 s_2\sqrt x+\frac34x^{1/3}+o(x^{1/3}).
\]
No nonabelian GRH is needed for this correction. At the \(\sqrt x\) target it leaves the oscillation problem wholly in the actual prime row.

For the standalone signed top channel \(\chi_{\rho_*}/2^k\), its square character on \(g\) is \(\prod_i(2\mathbf1_{g_i\\mathrm{\ central}}-1)\), an abelian quotient function of mean \((-1/2)^k\). Thus deleting squares causes a leading bias \(-\frac23(-1/2)^k\sqrt x\) in the prime-only ramp relative to the full logarithmic-derivative ramp, with error \(O(x^{1/3})\) using only Dirichlet critical-line bounds. The sign alternates with the number of quaternion factors. This is a prime-power bias, not a claim about the eventual sign of the prime signal or the central-zero contribution.

## One explicit arithmetic target and the remaining estimate

Schmid's [Quaternion extensions with restricted ramification](https://www.impan.pl/shop/en/publication/transaction/download/product/83580#page=1) gives Dedekind's \(Q_8\) field, also expressible as
\[
 K=\mathbb Q\!\left(\sqrt{(2+\sqrt2)(3+\sqrt3)}\right),
\]
ramified only at \(2,3\), with center-fixed field \(\mathbb Q(\sqrt2,\sqrt3)\). The top degree-two character is induced from either order-four character on a cyclic subgroup of index two; its Artin L-function is the finite-order Hecke L-function on the corresponding quadratic field. More generally the irreducibles of \(Q_8^k\) are all monomial by taking products of these inducing data, so no open Artin holomorphy assumption is hidden here.

At \(k=1,\eta=0\) the prime weights are \(2\) on identity, \(0\) on the central involution, \(1\) elsewhere. Their deviation from the ordinary prime row is the signed top character \(\theta/2\). At \(p\ne2,3\) it vanishes unless \(p\equiv1,23\bmod24\). On those two classes choose \(a^2=2\) and \(b^2=3\bmod p\). The signed value is \(+1\) when \((2+a)(3+b)\) is a square modulo \(p\), and \(-1\) otherwise by the defining quadratic extension of the center-fixed field. This is independent of choices: \((2+a)(2-a)=2\) and \((3+b)(3-b)=6\) are squares in those fields. For example \(p=23\) gives \((a,b)=(5,7)\), radicand \(1\), hence \(+1\); \(p=47\) gives \((a,b)=(7,12)\), radicand \(41\), hence \(-1\). They are in the same rational progression. The optimized square row, in contrast, is exactly twice the unsigned prime row in the two classes \(1,23\bmod24\) readdressed by squaring.

The analytic target that survives is a critical-scale bound on the negative part of the nonnegative weighted **prime** ramp after subtracting its main term, not on a power remainder. At \(\eta=0\) and \(k=1\) only the zeta and \(\theta\) detectors occur, with positive coefficients. The one-sided Mellin argument in the handoff still detects real exceptional zeros: poles from zeros have negative real residue at real zeros, and shared zeros add instead of canceling. The weights and the abelian correction establish the normalization and isolate the remaining nonabelian prime comparison, but do not bound it.

A next pass can work directly with the exact Legendre-like sign in that fixed rational progression. Elementary cancellation in the residue classes only sees the abelian square row and cannot distinguish the two exhibited primes' quaternionic signs.
