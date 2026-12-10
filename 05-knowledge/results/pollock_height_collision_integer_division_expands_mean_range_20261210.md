# Exact collision separation expands the Pollock height census to \(h\ll X^{1/5}\)

This sharpens the range of [Shannon's quarter-pair height count](https://github.com/eliottcassidy2000/math/commit/d370b8393e186d8df662e75d3a83ec06a3d8a34b). Its linear CRT phase moment already suffices for every \(Y=X^\eta\) with \(0<\eta<1/5\), improving \(1/11\). The new ingredient is exact **integer division at a collision**, rather than comparing the asymptotic locations of two real branches. We keep the same specified representation family, with repeated summands allowed, and count pairs \((h,M)\), not distinct heights across different \(h\).

For fixed \(A,B\) and \(h\) a multiple of 8 let
\[
Q_h(z)=-5z^3+\frac{25h}{2}z^2+(4A-10h^2)z+\frac83(h^3+6B-h),
\qquad
M_h(z)=\frac{Q_h(z)^2+5z^2-9hz+4h^2+2-8A}{4h}.
\]
These are the exact integer parameter formulae of the quarter-pair family. The polynomial \(Q_h\) has integer coefficients. There is a constant \(C=C(A,B)\) such that \(M_h\) is injective on the integer set \(|z|>Ch\), uniformly in \(h\). This assertion does not require \(h\) to be prime to 3 or 5 modulo its dyadic factor.

## Divide the equality before estimating it

Suppose \(z_1\ne z_2\) and \(M_h(z_1)=M_h(z_2)\). Set \(U=z_1+z_2\) and
\[
 D=\frac{Q_h(z_1)-Q_h(z_2)}{z_1-z_2}
  =-5(z_1^2+z_1z_2+z_2^2)
       +\frac{25h}{2}U+4A-10h^2.
\]
Dividing the exact equality by \(z_1-z_2\) gives the integer identity
\[
                D\bigl(Q_h(z_1)+Q_h(z_2)\bigr)=9h-5U .
\]
When \(Z=\max(|z_1|,|z_2|)>Ch\), the negative quadratic term makes \(|D|\gg Z^2\): use \(z_1^2+z_1z_2+z_2^2\ge(z_1^2+z_2^2)/2\), while the other terms are \(O(hZ+h^2+1)\). The right side is \(O(Z+h)\). Choose \(C\) large enough, remembering \(h\ge8\), so \(|9h-5U|<|D|\). Integrality then forces both factors of the equation's right side to vanish in the sense that \(Q_h(z_1)+Q_h(z_2)=0\) and \(U=9h/5\).

If \(5\nmid h\) there is no such \(U\). Otherwise put \(V=z_1z_2\). The coefficient of \(V\) in \(Q_h(z_1)+Q_h(z_2)\), expressed in \(U,V\), is \(15U-25h=2h\); everything else is \(O(h^3)\) since \(U=9h/5\). Thus \(|V|=O(h^2)\). The roots with sum \(O(h)\) and product \(O(h^2)\) both have modulus \(O(h)\), contradicting \(Z>Ch\) after increasing \(C\). In fact this proves the stronger statement that *all* collisions are confined to \(|z_i|\le Ch\), including collisions between a small and a far parameter.

## Counting in the larger uniform range

Take \(A=16,B=9\) as in the earlier census, fix \(s\in\{3,5,6\}\), and let \(h=2^s b\), \((b,6)=1\). Retain Shannon's notation \(R(h)\) for the number of admissible classes mod \(8b\) and its first moment \(\sum_{h\le Y}R(h)\sim C_sY\), on this layer. For \(|z|>Ch\), the polynomial has monotone signs of its derivative on the two tails, \(M_h(z)\asymp |z|^6/h\), and all indices are positive after increasing \(C\). The cutoff on either tail is
\[
               |z|=(4hX/25)^{1/6}+O(h)
\]
uniformly when \(X^{1/6}h^{1/6}\gg h\). This follows already from \(Q_h(z)=-5z^3+O(hz^2+h^2|z|+h^3)\), or by the mean value theorem for the leading sixth power.

If \(Y=X^\eta\) with \(\eta<1/5\), the displayed cutoff dominates the discarded \(O(h)\) segment uniformly. Since the residue modulus \(8b\) is comparable to \(h\) on the fixed layer, discarding that initial segment and shifting each endpoint by \(O(h)\) now costs only \(O(1)\) counts per class. Exact injectivity on the tails therefore gives
\[
 2^{s-2}(4/25)^{1/6}X^{1/6}R(h)h^{-5/6}+O_s(R(h))
\]
actual heights for each \(h\). The omitted small parameters can add at most the same error. Partial summation gives \(\sum_{h\le Y}R(h)h^{-5/6}\sim6 C_sY^{1/6}\); the total error is \(O(Y)\), which is little-o of \((XY)^{1/6}\) in this larger range. Hence the original height asymptotic, with exactly the same constant,
\[
               6 C_s\,2^{s-2}(4/25)^{1/6}(XY)^{1/6},
\]
holds up to every exponent below \(1/5\). At the transition \(h\asymp X^{1/5}\) the leading sextic scale and the natural \(O(h)\) initial segment are comparable, so this proof does not claim the same asymptotic there.
