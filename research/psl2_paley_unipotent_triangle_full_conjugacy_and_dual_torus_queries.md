# Complete PSL2 conjugacy in the Paley frame: trace and one triangle

[Euler's general signed quadratic read](https://github.com/eliottcassidy2000/translations/commit/fe72c6a11b0b19b79621d502ec1324bb2f0471d1) gives the rough projective type on \(q+1\) vertices. [Shannon's A5 orbital](https://github.com/eliottcassidy2000/math/commit/59a63bae2c127e2ea2ade4fde5441fab57ac1d59) distinguishes both order-five classes in the smaller acting group. The entire PSL2 action is two-transitive, so there is no nontrivial unsigned orbital of ordered pairs. The signed Paley frame does have the missing local conjugacy test: a marked triangle reading the sign of a unipotent. In matrix coordinates it is an invariant **quadratic**, not a new fixed-point sample.

## The missing unipotent sign

Let \(q\equiv3\pmod4\), \(\chi\) the quadratic character of \(\mathbb F_q\), and \(A_{ij}=\chi(\det(v_i,v_j))\) off the diagonal on the projective lines; \(A_{ii}=0\). For \(g\in\mathrm{PSL}_2(q)\) use a lift \(G\in\mathrm{SL}_2(q)\) and its signed monomial action \(Me_i=d_i e_{g i}\), with \(d_i=\chi(c_i)\) if \(Gv_i=c_i v_{gi}\).

For a nonidentity unipotent g let P be its unique fixed line. For **any** Q different from P define
\[
\epsilon(g)=A_{P,Q} A_{Q,gQ} A_{gQ,P}.
\]
This is independent of the vertex signs (each appears twice), of Q, and of frame changes in PSL2. Indeed normalize the lift to trace 2 and conjugate it in SL2 to \(\begin{pmatrix}1&a\\0&1\end{pmatrix}\), with \(a\ne0\). Use P at infinity and Q represented by \((x,1)\). The determinants of the three oriented pairs are \(1,-a,-1\), so \(\epsilon(g)=\chi(a)\). Two such translations are SL2-conjugate precisely when their parameters differ by a square: a conjugator must preserve their common fixed line and thus is triangular with diagonal entries \(t,t^{-1}\), changing \(a\) by \(t^2\). This distinguishes the two unipotent classes. The inverse has the other sign since \(-1\) is nonsquare.

An invariant quadratic on the signed action recovers this same sign everywhere, extended by zero off the nonidentity unipotents:
\[
\epsilon(g)=-\frac{1}{q}\operatorname{tr}(M)\operatorname{tr}(AM).
\]
Changing \(G\) to \(-G\) changes both trace signs, and switching representatives conjugates both \(A\) and \(M\) by the same diagonal sign matrix. For the normalized unipotent lift, \(\operatorname{tr}M=1\) and the other trace is \(-q\chi(a)\). For the identity \(\operatorname{tr}(AM)=0\). For a semisimple noncentral lift note that
\[
\operatorname{tr}(AM)=\sum_{[v]\in\mathbb P^1(\mathbb F_q)}
   \chi\!\left(\det(v,Gv)\right).
\]
The binary form \(\det(v,Gv)\) has discriminant \(\operatorname{tr}(G)^2-4\), hence is nondegenerate in this case. Summing the quadratic character on all vectors and dividing by \(q-1\) gives zero: in the split case the form is a scalar multiple of \(xy\); in the nonsplit case it is a scalar multiple of a norm form and all nonzero norm values have equal multiplicity. This proves the formula.

## Full projective conjugacy and the limit of unmarked traces

The two reads
\[
\left(\operatorname{tr}(G)^2,\ \epsilon(g)\right)
\]
determine the entire PSL2-conjugacy class. A squared trace of 4 comprises identity and the two unipotent classes, separated by \(\epsilon=0,+1,-1\). Away from trace squared 4, choose signs of the lifts to make their traces equal. Their nondegenerate characteristic polynomials agree, so they are GL2-conjugate. The determinant map on the GL2 centralizer is surjective: it is the product on the split eigenlines or the norm from the quadratic extension in the nonsplit case. Correcting the conjugator by a centralizing matrix makes its determinant one. Thus the two reads are sufficient without a separate identity flag.

There is a genuine obstruction even if every **unmarked** signed power trace of M is retained. The two unipotent classes have lifts of order \(p=\operatorname{char}\mathbb F_q\) with one fixed line and all remaining cycles of length p. Their canonical signed-circle products are all positive because \(M^p=I\). Signed cycle type completely determines conjugacy by an arbitrary signed permutation (switch along each cycle to leave only its total sign), so they are indistinguishable under such forgetful conjugacy and have identical traces of every power. The marked relation A, or the fixed-line triangle, is what restores the missing class. As usual an unordered polynomial factorization determines cycle types, not the extra marked Frobenius information by itself.

## Optimal fixed power queries without knowing the torus

[Euler's fixed-query bound](https://github.com/eliottcassidy2000/translations/commit/66c8f889c813478d8e693bdbafc28970f2a76a6d) for a known cyclic torus of order \(N=2^a\prod_{\ell\ {\rm odd}}\ell^{b_\ell}\) is \(K(N)=\lceil a/2\rceil+\sum_\ell b_\ell\) queries to \(\operatorname{tr}(M_{g^k}^2)\). The minimum for finding the exact order of an *arbitrary* \(g\in\mathrm{PSL}_2(q)\), including both tori and the unipotents, is
\[
\max\{K((q-1)/2),\,K((q+1)/2)\}.
\]
Each torus gives the lower bound. For the upper bound pad their two fixed lists to the larger length. Their periods \((q-1)/2,(q+1)/2\) are coprime; use the Chinese remainder theorem to combine the two requested exponents at each query, also requiring \(k\equiv1\pmod p\) for every query. Under this joint list, the nonidentity outputs for the split torus, nonsplit torus (including its involution), and unipotents are respectively 2, \(\{0,-(q+1)\}\), and 1. They are disjoint. Every nonidentity torus element has at least one nonidentity answer because its torus list distinguishes it from the identity. This supplies the unknown-type cost with no additional query. It does not replace the marked conjugacy test.

The [A5 order-five principal-dependent bound](https://github.com/eliottcassidy2000/math/commit/9ecc610a821c2b32d4c98cb042af12bb182f3cf6) concerns the signed prime streams read after such local classification. The new marks neither change its coefficient region nor prove an arithmetic knot bound.

## Archive draws

- [Factorial–Jacobian alternation](https://github.com/eliottcassidy2000/math/blob/3d6b63fb2700a4fdabced04416b1d60d038b2ed8/07-reflections/factorial-jacobian-operation-response-alternation-root-20260815.md): the pointed response can survive after scalar moments have collapsed; here the sign is a closed three-vertex response.
- [Pell digits with two clocks](https://github.com/eliottcassidy2000/math/blob/3d6b63fb2700a4fdabced04416b1d60d038b2ed8/05-knowledge/results/hardy_rank_two_pell_digits_effective_fourier_and_single_clock_20261212.md): genuinely independent periods require a named compatibility test; here coprime periods permit exact simultaneous CRT scheduling.
- [Level-11 frieze on simplex slots](https://github.com/eliottcassidy2000/math/blob/3d6b63fb2700a4fdabced04416b1d60d038b2ed8/05-knowledge/results/level11_simplex56_frieze_jacobian_20261206/README.md): the projective clock and the full determinant-one frame record different Frobenius data; this test specifies precisely what can be recovered from each.
