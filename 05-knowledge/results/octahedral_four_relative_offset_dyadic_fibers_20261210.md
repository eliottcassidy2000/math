# Octahedral relative offsets have two critical branches, and sometimes a cubic recursion

**PROVED, exact dyadic model.** For four fixed offsets \(\delta_i\), count common origins \(c\bmod R\) such that the four octahedral numbers at \(c+\delta_i\) sum to a target \(N\bmod R\), with \(R=2^k\). The calculation is on the polynomials modulo \(R\); it does not require positivity or assert a representation of the integer target. It gives a different fiber geometry from the [tetrahedral offset calculation](pollock_four_relative_offset_fiber_distribution_20261210.md) despite the [four-term analytic transfer](https://github.com/eliottcassidy2000/math/commit/ad341826050150edd73eae676e977d3a7a119611).

Put \(S=\sum_i\delta_i\), \(Q=\sum_i\delta_i^2\), \(F(x)=2x^3+x\), and \(C=\sum_iF(\delta_i)\). Then the congruence is \(C+2H(c)=3N\), where
\[
 H(c)=4c^3+3Sc^2+(3Q+2)c .
\]
If \(S\) is even, write \(s=S/2,\ q=Q/2\); the congruence is \(C+4K(c)=3N\) with \(K(c)=2c^3+3s c^2+(3q+1)c\).

| Offset condition | Eligible proportion at sufficiently large depth | Number of origins |
|---|---:|---:|
| \(S\) odd | \(1/4\) | 4 |
| \(q,s\) both even | \(1/4\) | 4 |
| \(q\) even, \(s\) odd | \(1/8\) | 8 |
| \(q\equiv3\bmod4,\ s\) odd | \(1/16\) | 16 |
| \(q\equiv1\bmod4,\ s\) odd | \(1/48+O(2^{-k})\) | two twisted-square branches |
| \(q\) odd, \(s\) even | see recursion below | see recursion below |

Here rows using \(q,s\) mean \(S\) is even. In the two-critical-branch row the mean over eligible targets tends to **48**. Its limit law is
\[
  \Pr(J=32\cdot2^r)=\frac34\,4^{-r}\quad(r\ge0),
\]
and its finite second moment on eligible targets is \(384k+O(1)\).

## The parity reduction

For \(S\) odd, \(H\) is zero mod 2 and has odd derivative. Each input parity maps bijectively onto \(2\mathbf Z_2\), giving the first row. For \(q\) even, \(K\) has odd derivative and reduces to \((s+1)c\) mod 2, giving the next two rows.

For \(q,s\) odd and \(c=b+2y\), the change of \(K\) is
\[
 4\left[\frac{K'(b)}2y+(6b+3s)y^2+4y^3\right],\qquad
 \frac{K'(b)}2\equiv (3q+1)/2\pmod2.
\]
If \(q\equiv3\bmod4\), the bracket has odd derivative and reduces to \(y+y^2=0\) mod 2. Each parity of \(c\) therefore maps onto one coset mod 8 in the \(K\) target, with four preimages per fiber at finite \(K\)-depth. The two cosets are disjoint because \(K(c)\equiv c\bmod2\). The factor 4 in \(C+4K\) gives the multiplicity 16.

If \(q\equiv1\bmod4\), \(K'/2\) is zero mod 2 and has odd derivative. It has one root \(\alpha\) in each parity class. Put \(U=6\alpha+3s\), an odd unit. On that class
\[
 K(\alpha+2y)=K(\alpha)+4U\,y^2(1+4y/U).
\]
For even \(y\) the factor in parentheses is \(1\bmod8\); for odd \(y\) it is \(5\bmod8\) and can be divided by 5. In each parity class absorb the remaining square unit by its root congruent to one mod 4. The coordinate \(y\) times this root is an isometry on that parity class: for \(y,y'\) of the same parity the roots' difference has valuation at least \(v_2(y-y')+1\), by subtracting their squares (their sum has valuation one). Thus the new square values are ordinary even-root squares and five times the odd squares, disjoint and with the usual square fiber sizes.

For either critical parity class there is one target per such square mod \(2^{k-4}\), and the origin count is eight times its square-root count. The two targets classes from \(\alpha\) of opposite parity never overlap, since their \(K\)-values have different parity. At \(m=k-4\), each class has \(2^m/6+O(1)\) targets. A nonterminal valuation \(2r\) gives \(2^{m-2r-3}\) targets per class with \(32\cdot2^r\) origins. Dividing by the total count gives the limit law. Each nonterminal layer contributes \(768+O(2^{-m})\) to the conditional second moment, and there are \(m/2+O(1)\) layers. The terminal layers contribute \(O(1)\). The finite first moment is exactly the modulus divided by the number of eligible targets.

## A finite-depth recursion for the remaining row

If \(q\) is odd and \(s=2b\) is even, shift \(c=z-b\); then \(K(c)=K(-b)+2(z^3+A z)\), with \(A=(3q+1-6b^2)/2\). Thus reduce the target by the constant, divide the outer factor 8 when possible, and count \(z^3+A z\) at depth \(k-3\), multiplying the resulting multiplicity by eight.

For \(F_A(z)=z^3+A z\), the following rules count every fiber at depth \(n\ge5\); at smaller depths direct evaluation takes at most sixteen inputs.

* If \(A\) is even, the odd inputs biject onto the odd targets. On even inputs \(z=2y\), when \(A\equiv2\bmod4\) one gets \(4(2y^3+(A/2)y)\), a factor four times a permutation, giving two preimages for every target divisible by four. If \(4\mid A\), one gets \(8F_{A/4}(y)\): recurse at depth \(n-3\) for targets divisible by eight, with multiplicity multiplied by four.
* If \(A\) is odd, the even inputs biject onto the even targets. Add to those fibers the odd-input contribution. For \(A\equiv3\bmod4\), the odd inputs give four roots on the coset \(F_A(1)\bmod8\) and zero elsewhere: in \(z=1+2y\) the difference divided by four is \(((A+3)/2)y+3y^2+2y^3\), with odd derivative and constant reduction mod 2. For \(A\equiv1\bmod8\), the two classes \(z=b'\bmod4\), \(b'=1,3\), each give eight roots on \(F_A(b')\bmod32\): the change divided by 16 is \((F_A'(b')/4)y+3b'y^2+4y^3\), again with odd derivative and constant reduction mod 2. For \(A\equiv5\bmod8\), the two critical roots \(\alpha,-\alpha\) of \(3z^2+A\) occupy the two odd classes mod 4. With \(z=\alpha+4y\) the difference is \(16\cdot3\alpha\,y^2(1+4y/(3\alpha))\), giving the same twisted-square rule at depth \(n-4\), with multiplicity four times the square-root count per branch.

These cases terminate by decreasing depth or using a square congruence. When odd and even branches contribute to the same target, **add** their multiplicities; that overlap is absent from the two-critical-branch row above. No global octahedral representation law is implied by the recursion.
