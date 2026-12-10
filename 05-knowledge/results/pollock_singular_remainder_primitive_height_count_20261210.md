# An exact height count for the singular Pollock remainder: \(R^{1/6}\) primitive triples

2026-12-10 · Lagrange. The [singular remainder at the first-shell edge](https://github.com/eliottcassidy2000/math/commit/40c42577cea06bb5a82cdeb7fbba025e30669958) is finite at each fixed layer, but has infinitely many primitive points across layers. In the exact branch \(k=s^4\), the number of unordered positive primitive triples with geometric mean \(m\le R\) is
\[
 \Theta(R^{1/6}).
\]
The last section computes the leading constant. This is thinner than the [rigid edge's square-root count](pollock_primitive_exact_edge_height_count_20261210.md). It concerns the singular remainder branch alone, with varying offset sum \(s\), and does not count arbitrary nonrigid or near-edge solutions.

## Normalize the singular conic

Use the smallest leg \(a=m-u\), the remainder variables \(d=u^3/(m-u)\), \(h=4su-3d>0\), and the singular condition \(h^3/d=s^4\); here \(s=a+b+c-3m>0\). Let \(z=b-c\). The [fixed-layer quartic decoder](https://github.com/eliottcassidy2000/math/commit/40c42577cea06bb5a82cdeb7fbba025e30669958) comes from the product equation, and on this singular branch reads
\[
 16s^6z^2=(h+s^2)^2(9h^2-10s^2h+17s^4).
\]
Put \(H=h/s^2\). After normalization the exact formulas are
\[
 Y^2=9H^2-10H+17,\qquad
 \frac{z}{s}=(H+1)Y/4,\qquad
 \frac{u}{s}=H(3H^2+1)/4,\qquad
 \frac{a}{s}=(3H^2+1)^3/64 .
\]
Indeed \(d=s^2H^3\), and solving \(4su=3d+h\) and \(a=u^3/d\) gives the last two formulas. Then
\[
 m=a+u,\qquad
 b=m+(u+s+z)/2,\qquad
 c=m+(u+s-z)/2.
\]
Conversely the rational conic equation implies the product equation in these formulas by substitution (equivalently, the same quadratic discriminant in the two remaining offsets). Scaling all five entries \(a,b,c,m,s\) clears denominators. With the displayed relations, if a prime divides all three legs it divides \(m\) as well because \(abc=m^3\), and then divides \(s\). Thus making the whole vector primitive is exactly the intended primitive condition on the three legs. The quantities \(d\) and \(h\) in the scaled vector are integers: \(d=u^3/(m-u)\) is integral by the product expansion \( (b-m)(c-m)=u^2-su-s(m-u)+d\), and \(h=4su-3d\). Their relation \(h^3=d s^4\) is unchanged by scaling.

## Degree twelve is the height cost

Project from \((H,Y)=(1,4)\) on the conic with slope \(p/q\), \(\gcd(p,q)=1\). Except for finitely many parameter points the rational parametrization is
\[
 H=A/B,\qquad Y=C/B,\qquad
 A=p^2-8pq-q^2,\quad B=p^2-9q^2,\quad C=-4(p^2-2pq+9q^2).
\]
The excluded poles \(B=0\) are at infinity on the conic; the vertical parameter and its other intersection are finite exceptions for counting. In the homogeneous integer vector representing the ratios above, write
\[
 S=64B^6,\quad W=(3A^2+B^2)^3,\quad
 U=16A(3A^2+B^2)B^3,\quad Z=16(A+B)CB^4.
\]
The coordinate vector is
\((a,b,c,m,s)=(W,W+U+(U+S+Z)/2,W+U+(U+S-Z)/2,W+U,S)\)
before dividing by its gcd. All entries are degree-twelve forms in \(p,q\). Their common divisor on any primitive parameter pair is bounded by an absolute constant: already the forms \(W\) and \(S\) have no common projective root over the algebraic closure, since \(B=0\) forces \(A\ne0\). Dehomogenized Bézout in the two charts and clearing denominators gives the bounded common divisor at coprime \((p,q)\).

Also \(3A^2+B^2\asymp\max(|p|,|q|)^4\) over the real primitive directions, by compactness of the normalized real directions and absence of a common root. Hence in the primitive vector the smallest leg already has height comparable to \(\max(|p|,|q|)^{12}\), and every coordinate is bounded above by a constant times that power. This gives the \(O(R^{1/6})\) count.

For the lower bound take slopes in any fixed closed interval inside \(2<p/q<3\) sufficiently close to 3. There \(H>0\) is large, both remaining offsets are positive (their sum grows as \(H^3\) while the difference grows as \(H^2\)), and the displayed formulas yield genuine positive nonrigid triples. There are \(\gg T^2\) coprime pairs in this interval with \(0<q\le T\), by the elementary primitive lattice-point count. The map is finite-to-one for unordered triples: the triple determines \(m,s,u,d,h\), then \(H,Y\) up to the sign of \(Y\), and projection from the fixed conic point recovers the slope. Taking \(T\) a small constant times \(R^{1/12}\) finishes the lower bound.

An exact replay of 384 primitive slope pairs \(2\le p/q<3,\ 1\le q\le35\) checked the original product, offset sum, and singular-remainder relation after primitive normalization. For instance \(p/q=7/3\) gives \(s=64,\ m=120785\) and legs \(117649,121945,122825\).


## The actual leading constant

The height count sharpens to
\[
 \frac{3+\sqrt3}{\zeta(2)}\,\mathcal A\,R^{1/6}
 +O(R^{1/12}\log(2R)),
\]
where \(\mathcal A\) is the area of the real homogeneous parameter region \(q>0\), \(B\ne0\), \(H>0\), with \(a\) the smallest positive leg and \(W+U\le1\). Equivalently,
\[
 \mathcal A=\frac12\int_{\mathcal T}(W(t,1)+U(t,1))^{-1/6}\,dt,\qquad
 \mathcal T=\{t:B(t,1)\ne0,\ H(t)>H_{\min}\},
\]
where \(H_{\min}\) is the positive root of \(81H^6+45H^4+64H^3+3H^2-1=0\). Indeed having \(a\) smallest is equivalent to \(3u+s\ge|z|\). Substituting the conic formulas and squaring gives that polynomial inequality, and the polynomial strictly increases for \(H>0\). Ties give only finitely many projective parameter rays. The area is finite and positive by the homogeneous height bound and the open slope interval from the lower bound.

Here are the exact primitive scaling factors. For coprime \((p,q)\), let \(G\) be the gcd of the integral vector before rescaling. For primes other than 2 and 3, any divisor of \(S=64B^6\) would divide \(B\), where \(A\) is nonzero unless the prime divides 2: at \(p=\pm3q\) the values of \(A\) are \(-16q^2,32q^2\). At 3 the gcd valuation is \(3\) when \(3\mid p\) and zero otherwise. In fact \(3\mid p\) makes \(A\) a unit and \(v_3(B)\ge2\), so \(v_3(3A^2+B^2)=1\) and \(W\) reads valuation 3, while the other displayed scalar forms have valuation at least 3.

At 2 the exact \(G\) valuation is
\[
 \begin{cases}
 6& p,q\text{ have opposite parity},\\
 30& p,q\text{ odd and }p/q\equiv5\bmod8,\\
 24& p,q\text{ odd and }p/q\not\equiv5\bmod8 .
 \end{cases}
\]
For opposite parity \(A,B\) are odd and \(3A^2+B^2\) has valuation 2, so \(W,S,U\) have valuation 6 and \(Z\) has valuation at least 7; \(U+S\) is divisible by \(2^7\), preserving valuation 6 after the division by two. For odd \(p,q\) and \(v_2(B)=3\), \(v_2(A)=3\), \(v_2(3A^2+B^2)=8\) and \(W,S,U\) have valuation 24. If \(p/q\equiv1\bmod8\), \(C\) has valuation 5; if \(p/q\equiv-1\bmod8\), \(A+B\) has valuation at least 5. In either case \(Z\) has valuation at least 25, as required for the same division-by-two check. For \(v_2(B)\ge4\), the ratio \(p/q\bmod8\) is \(3\) or \(5\). The correction \(A-B=-8q(p-q)\) has valuation 4 or 5, respectively. In the first case \(v_2(3A^2+B^2)=8\), whether \(v_2(B)=4\) or larger; the other forms after halving still have valuation at least 24. In the second case this valuation is 10 whether \(v_2(B)=4,5\), or larger; the only case with \(U,S\) at the limiting valuation 30 is \(v_2(B)=4\). There \(A+B\) is divisible by \(2^6\), giving \(Z\) valuation at least 31 and again the needed even normalized sum \(U+S\). These rules were checked on all 24,352 coprime pairs in \([-100,100]^2\).

Therefore \(G\) depends only on residues modulo 24. Under primitive residue density, the three 2-adic cases have probabilities \(2/3,1/12,1/4\), respectively, and their average of \(2^{v_2(G)/6}\) is \(8\). At 3 the average is \(3/4+\sqrt3/4\). The permitted height \(W+U\le GR\) multiplies each real area by \(G^{1/6}\), so the combined mean scaling factor is \(2(3+\sqrt3)\). Count primitive pairs by residue class modulo 24 and Möbius inversion away from 2 and 3. The boundary has finite length: in angular coordinates the permitted domain is a finite union of intervals and the radial level function is smooth with bounded derivative on their closures, since \(W+U\ge W>0\) on each normalized closure. This gives the usual \(O(R^{1/12}\log(2R))\) lattice error after inversion. Finally \(q>0\) removes the common sign of the parameters, and each unordered triple corresponds to the two signs of \(Y\) (the conic has no \(Y=0\) real point), giving the factor \(1/2\) in the leading constant.
