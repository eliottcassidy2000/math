# Pollock’s prime-centered critical slice has only a thin set of residue misses

Let \(p>3\) be a prime and \(M\) any positive multiple of \(p\). Using five distinct indices \(6x_i-1\), with \(\sum x_i=5M\) and \(|x_i-M|\ll\sqrt p\), one can hit all but \(O_\epsilon(p^{7/8+\epsilon})\) of the residues modulo \(p\). In fact each included residue has \(\gg \sqrt p\) distinct ordered witnesses in one fixed parameter box. This proves near-critical **congruence** coverage at the square-root index scale for this slice; it does not give actual integer equality, all residues, or unrestricted Pollock.

## One exact three-parameter channel

Use \(H=\lfloor\sqrt p/8\rfloor\), and take
\[
 6H<a\le 7H,\qquad 2H<u\le3H,\qquad H<v\le2H.
\]
Define \(b=u+v,\ c=u-v\), and
\[
 (y_1,\ldots,y_5)=(a+b,a-b,-a+c,-a-c,0),\qquad x_i=M+y_i.
\]
The five offsets are distinct: the two positive and two negative pairs are separated from zero by \(H\) for large \(p\), and \(b,c>0\). All \(x_i\) are positive for large \(p\), the sum constraint is exact, and the triple can be recovered from the ordered tuple. In fact no permutations of these ordered witnesses create new collisions, since the order of the five offsets is fixed across the box. For \(F(x)=36x^3-x=T_{6x-1}\) we have \(\sum y_i^3=6a(b^2-c^2)=24auv\), hence
\[
 \sum_i F(M+y_i)=5F(M)+432M(a^2+u^2+v^2)+864auv
 \equiv 864auv \pmod p.
\]
When \(M=p\), the individual tetrahedral values lie in a window of width \(O(p^{5/2})=O((5F(p))^{5/6})\), the previously identified critical near-balance scale. The total, with its linear variations canceled, lies within \(O(p^2)\) of \(5F(p)\).

## Product variance

Write \(A,U,V\) for the three intervals above and \(S_I(\chi)=\sum_{n\in I}\chi(n)\). The representation count \(R(r)\) for \(auv=r\bmod p\), \(r\ne0\), has mean \(\mu=H^3/(p-1)\). Multiplicative Parseval gives
\[
 \sum_{r\ne0}|R(r)-\mu|^2
 =\frac1{p-1}\sum_{\chi\ne1}|S_A(\chi) S_U(\chi) S_V(\chi)|^2 .
\]
The [Burgess bound, \(r=2\)](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf#page=34) for an interval and prime modulus gives \(|S_A(\chi)|\ll_\epsilon H^{1/2}p^{3/16+\epsilon}\). For either of the other intervals, the normalized fourth moment is the multiplicative energy. Every two-factor product is strictly below \(p\), so modular equality of products is literal integer equality. Its count is bounded by \(\sum_{n\le49H^2}d(n)^2\ll_\epsilon H^2p^\epsilon\) using the elementary divisor bound. Apply Cauchy–Schwarz to the two fourth moments. The variance is \(\ll_\epsilon H^3p^{3/8+\epsilon}\). Therefore the number of residues with \(R(r)<\mu/2\) is
\[
 \ll_\epsilon \frac{H^3p^{3/8+\epsilon}}{\mu^2}
 \ll_\epsilon p^{7/8+\epsilon}.
\]
The absent residue zero costs just one. The factor 864 is invertible, so these are exactly the claimed bounds for the tetrahedral witnesses. The earlier [complete fixed-sum local theorem](https://github.com/eliottcassidy2000/math/commit/9a53ae69c16df2b7b60b7b7d50d469cab53c8df1) applies to unrestricted residue representatives. It does not already yield witnesses of index radius \(O(\sqrt p)\). Conversely the present thin miss count is not a replacement for its exact local coverage.

## What is left after this reduction

For an arbitrary center \(M\bmod p\), the same ordered triples carry two marked invariants \(q=a^2+u^2+v^2\) and \(g=auv\), and the target offset modulo \(p\) reads \(432Mq+864g\). The product argument sees only the \(M\equiv0\) coefficient. There is an exact average reduction for the general coefficient: if \(L\) is the number of triples, and \(E\) counts ordered pairs of triples with the same \((q,g)\) modulo \(p\), then
\[
 \sum_{m,n\bmod p}\big(\#\{(a,u,v):432m q+864g=n\}-L/p\big)^2
 =p E-\sum_{q\bmod p}\#\{(a,u,v):a^2+u^2+v^2=q\}^2 .
\]
Indeed two lines of different slope meet once, equal lines meet \(p\) times, and distinct parallel lines do not meet. A bound \(E=o(p^2)\) would already make the exceptional *pair* fraction \(o(1)\), since \(L\asymp p^{3/2}\). The one-coordinate Burgess estimate cannot establish this. The next section resolves the collision problem in a different box, without giving a pointwise representation.

Direct finite diagnostics: at \(p=10007,100003,1000003\), the side lengths \(H\) are \(12,39,125\), and direct triple multiplication hits respectively \(1219,31489,669858\) nonzero residues. Separate exact expansion checks use the actual five offsets. These modest-prime counts need not be close to complete, since the mean is only asymptotic to \(\sqrt p/512\).

## Smaller diagonal box: coverage for almost every center–target pair

The collision problem above has an \(o(p^2)\) solution if one uses a more tightly correlated parameter box, still at index radius \(O(\sqrt p)\). Fix \(0<\delta<1/20\), put \(W=\lfloor p^{1/4+\delta}\rfloor\), and take the mean parameter \(s\) in \([\sqrt p/40,\sqrt p/30]\). Write
\[
(a,u,v)=(s+d_1,s+d_2,s-d_1-d_2)
\]
with \(2W<d_1\le3W\), \(W<d_2\le2W\). All three are positive and distinct for large \(p\). In the same offset formula, the three negative offsets are distinct precisely because \(a,u,v\) are distinct, the other two offsets are respectively zero and positive, and every offset is \(O(\sqrt p)\). The quadratic invariant \(q\) always lies in \((0,p)\).

Write \(D_2=\sum d_i^2\), \(D_3=d_1d_2d_3\), where \(d_3=-d_1-d_2\). The exact invariants are
\[
 q=3s^2+D_2,\qquad g=\tfrac52s^3-\tfrac12qs+D_3 .
\]
If two triples have the same \(q\bmod p\), their integer \(q\)'s agree. Their means then differ by an integer \(k\) with \(|k|\le K=C W^2/\sqrt p\) for an absolute constant \(C\). At fixed \(q\) the corresponding product difference is
\[
 g'-g=6s^2 k+O(W^3),
\]
uniformly: expanding at \(s\) leaves terms \(O(W^2|k|+\sqrt p\,k^2+|k|^3+W^3)=O(W^3)\).

Keep only means \(s\) such that, for every \(1\le k\le K\), the distance from \(6s^2 k/p\) to the nearest integer exceeds \(C'W^3/p\), with \(C'\) larger than the preceding error constant. Almost every mean in the given interval survives. Indeed for each fixed \(k\) the function \(6s^2 k/p\) has derivative \(\asymp k/\sqrt p\) and traverses \(O(k)\) integers, so at most \(O(\sqrt p\, W^3/p+k+1)\) integer means are excluded. Sum over \(k\): this excludes
\[
 O(\sqrt p\,K W^3/p+K^2+K)=o(\sqrt p),
\]
since \(K W^3/p\ll p^{-1/4+5\delta}\) and \(K^2\ll p^{4\delta}\).

For surviving triples, equal \((q,g)\bmod p\) now forces equal \(s\). Consequently \(g'-g=D'_3-D_3=O(W^3)<p\), so the integer products agree too. The sum \(3s\), the sum of squares \(q\), and the product \(g\) determine the triple as roots of the same monic cubic. Our boxes order \(a>u>v\), so the triples themselves agree. Thus \(E=L\) for \(L\asymp\sqrt p\,W^2\asymp p^{1+2\delta}\). The displayed line variance in the previous section is at most \(pL\). Except for \(O(p^3/L)=O_\delta(p^{2-2\delta})\) pairs \((M\bmod p,N\bmod p)\), the count is therefore at least \(L/(2p)\gg_\delta p^{2\delta}\). The shift by \(5F(M)\) is a bijection in each row of pairs. A center representative \(M\gg\sqrt p\) makes the five indices positive. Taking \(\delta\) arbitrarily close to \(1/20\) gives misses \(O_\epsilon(p^{19/10+\epsilon})\) of \(p^2\) pairs. This is an average over center classes: it does not assert nearly complete coverage at every preassigned center, and remains a congruence theorem.

## Historical transfers

Three fresh draws: [signed runner configurations and multiplicative energy](https://github.com/eliottcassidy2000/math/commit/efa51355657d8e279dcefa3bef33ca61217eac29) suggested turning the squared-difference channel into a product before estimating; [the quadratic-shell correlation calculation](https://github.com/eliottcassidy2000/math/commit/da6de73980bfdefe5a10b5c97e1d95164d544ca4) suggested isolating the nontrivial characters from the complete mean; [the Paley trace alternation audit](https://github.com/eliottcassidy2000/math/commit/6cf41740500c7102a24173d472b94c2c19880d92) cautions that a full trace can behave differently after conditioning on phase. The seminar’s marked transfer computations similarly distinguish two arithmetic coordinates; the adaptive apex discussion shows why knowing one probe’s true invariant is not enough to infer a second probe. The separate bank refinements by Gauss and Heraclitus improve deletion tolerance or spacing but leave the pointwise gap untouched. None of those results is an input to the prime-centered congruence calculation.
