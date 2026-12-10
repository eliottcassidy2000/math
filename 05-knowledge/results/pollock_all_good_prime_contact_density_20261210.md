# All good-prime densities from a binary valuation reader

2026-12-10 · Lagrange

**PROVED.** For \(G=cx^3+dy^3+f(u)+f(v)\), \(f(w)=Aw^3+Bw\), at any prime \(p\ge5\) prime to \(ABcd\), every local density \(\sigma_p(N)\), \(N\in\mathbf Z_p\), has the exact recursion below. Finite-field counts and the distance to each critical target suffice. There is a genuine difference between a split central contact and an anisotropic same-sign contact: at the latter, the contact can read **valuation parity** rather than valuation mean. This generalizes the [central density formula](pollock_central_kummer_exact_padic_square_class_20261210.md) and does not assert a global representation theorem.

## Binary valuation reader

Put \(Q=cX^3+dY^3\), with \(X,Y\) Haar on \(\mathbf Z_p\). For \(L\in\mathbf Z_p\) use
\[
 Z_L(z)=\mathbb E z^{v_p(Q-L)},\qquad
 C(L)=\#\{Q=L\bmod p\},\qquad
 b(L)=\mathbf1_{p\mid L}.
\]
The zero set \(Q=L\) has measure zero (fix \(Y\) and solve a nonzero cubic in \(X\)). Conditioning on residues yields the exact recursion
\[
 p^2 Z_L(z)=p^2-C(L)
 +[C(L)-b(L)]\,\frac{(1-1/p)z}{1-z/p}
 +b(L)R_L(z),
\]
where \(R_L(z)=z^{v_p(L)}\) for \(0<v_p(L)<3\) and \(R_L(z)=z^3 Z_{L/p^3}(z)\) for \(v_p(L)\ge3\), including \(L=0\). When \(L=0\), move the self term to the left; the extra denominator is \(p^2-z^3\). For nonzero \(L\), recursion terminates. The smooth residues have a geometrically distributed positive valuation by Hensel, while at the origin the binary cubic is divisible by \(p^3\) before deducting \(L\). In particular \(Z'_L(1)\) and \(Z_L(-1)\) exist: they are the mean and parity character, respectively.

## Apply the reader at each critical target

Start with \(A_p(N)/p^3\), where \(A_p(N)=\#\{G=N\bmod p\}\). If \(-B/(3A)\) is nonsquare modulo \(p\), it is already the full answer. Otherwise choose \(a^2=-B/(3A)\) in \(\mathbf Z_p\) and consider each of the four ordered critical pairs \((a_1,a_2)\in\{a,-a\}^2\), with \(t=f(a_1)+f(a_2)\). If \(p\nmid N-t\), ignore the pair. Otherwise subtract \(p^{-3}\) for its singular residue, and add the following contribution:

- If \(v_p(N-t)=1\), add zero.
- If \(v_p(N-t)\ge2\), set \(\lambda=(N-t)/p^2\). Add \(p^{-2}\) times the appropriate entry of this table:
\[
\begin{array}{c|cc}
 & \lambda\in\mathbf Z_p^\times & \lambda=pL\\ \hline
 \text{split} & 1-p^{-1} & (1-p^{-1})(2+Z'_L(1))\\
 \text{anisotropic} & 1+p^{-1} & (1+p^{-1})(1-Z_L(-1))/2
\end{array}
\]
Here the form is split for opposite signs, and for like signs exactly when \(p\equiv1\bmod4\).

To see this, use the same measure-preserving Morse change as in the central proof, obtaining a quadratic form with coefficients \(3Aa_1,3Aa_2\) plus the two original pure cubes. On the residue tube all four translated coordinates are multiples of \(p\). Dividing by \(p^2\) leaves a binary quadratic form equated to \(\lambda-pQ\), with normalized prefactor \(p^{-2}\). In the split case it is a unit times a product (the target's valuation is unchanged). In the anisotropic case it is a unit times \(S^2+T^2\), the norm from the unramified quadratic extension. For a nonzero target \(s\), the norm has density \((1+p^{-1})\mathbf1_{2\mid v_p(s)}\): the common valuation of \(S,T\) contributes half the norm valuation, and the norm maps Haar units onto Haar units. Finite norm densities are uniformly bounded, so averaging the formula is legitimate even near zero. The split product has density \((1-p^{-1})(1+v_p(s))\); convergence under the average follows from the reader's finite first moment. For \(\lambda=pL\), the valuation of \(s=\lambda-pQ\) is \(1+v_p(Q-L)\), explaining the opposite parity in the last entry. For \(\lambda\) a unit that valuation is zero. At the central target the opposite-sign pairs both contribute, and the recursion collapses to the previously stated rational correction.

## Sharp two-thirds continuity at the cusps

The target function \(N\mapsto \sigma_p(N)\) is \(2/3\)-Hölder on \(\mathbf Z_p\) (the constant may depend on \(p\) and the coefficients). If there is a split critical square, the exponent is sharp at each \(t\in\{0,\pm2 f(a)\}\). The anisotropic contact also produces a sign alternation once every three valuation levels.

Indeed let \(N=t+p^{v}u\), \(u\) a unit, \(v\ge3\), and write \(v-3=3k+s\) with \(0\le s\le2\). At every common recursion step the non-origin terms in \(Z_L-Z_0\) cancel. Hence
\[
 Z_{p^{3k+s}u}(z)-Z_0(z)
  =(z^3/p^2)^k\,[Z_{p^su}(z)-Z_0(z)].
\]
The derivative at \(1\) scales by \(p^{-2k}\), since the difference itself vanishes at \(1\); evaluation at \(-1\) scales by \((-1)^k p^{-2k}\). The remaining base terms are uniformly bounded since only the unit residue of \(u\) can matter. For \(s=1,2\) the base derivative is \((s-3-Z'_0(1))/p^2\), never zero. The base parity difference is \(((-1)^s+Z_0(-1))/p^2\), also nonzero: \(Q\) has both even and odd valuation with positive probability, using a nonzero residue of \(Q\) and its scaling by \(p^3\). At a central critical target the two opposite-sign cusp contributions are identical, not canceling. At a noncentral target there is only one critical pair at that residue. These facts give the asserted sharpness.

More explicitly, for two distinct targets \(N,N'\) agreeing modulo \(p^w\), if their valuations of contact with a critical \(t\) are both less than \(w\), those valuations and the leading unit residues agree, so that correction is identical. If one valuation is at least \(w\) then both are, and comparison with \(t\) gives \(O(p^{-2w/3})\). Smooth residue terms are locally constant. This proves the global Hölder statement, including the case of no rational critical roots, where the entire function is locally constant.

**Hostile test.** Take \(p=7,\ f(w)=w^3-3w,\ (c,d)=(1,2)\). The like-sign pair \(u=v=1\) gives \(t=-4\); its quadratic form is anisotropic. At \(N=-4+7\) its residue has no lifts. At \(N=-4+7^2\) the norm's target is a unit; at \(N=-4+7^3\) only the even valuations of \(1+v_7(Q-1)\) contribute. The three targets have the same residue modulo 7 but different densities. For a finite replay, zero-bin cyclic convolution of the four histograms shifted to those targets, modulo \(7^4\), gives respectively \(14365884092,14688712948,14435061704\) solutions. At the same finite depth, the norm for a target zero modulo \(p^n\) has normalized count \(p^{n-2\lceil n/2\rceil}\), not its off-zero formula; this is why the averaging step must be justified rather than treating the central norm value pointwise.

**Typed connection.** The binary generating function evaluates at two different probes, a derivative at \(1\) and a value at \(-1\). Rank alone does not select the probe; the split type of the tangent quadratic does. The payoff is an explicit contact response including the high-conductor terms, not merely the residue count or an error bound.
