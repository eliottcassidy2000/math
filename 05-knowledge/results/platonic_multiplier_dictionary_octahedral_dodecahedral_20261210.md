# A multiplier distinction between tetrahedral, octahedral, and dodecahedral numbers

December 10, 2026. [Euler's tetrahedral classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796886299623689) gives a comparison across the dyadic and ternary towers. The same primitive remainder yields a signed comparison with the octahedral family, and the dodecahedral family is an exact residue slice of the tetrahedral family.

Let the positive tetrahedral, octahedral and dodecahedral sequences be \(T_n=n(n+1)(n+2)/6\), \(O_n=n(2n^2+1)/3\), and \(D_n=n(3n-1)(3n-2)/2\). The positive same-family multiplier pairs for the six specified ratios are:

| Ratio | Tetrahedral | Octahedral | Dodecahedral | Cubes |
| --- | --- | --- | --- | --- |
| 2 | 10 to 20 | none | none | none |
| 3 | none | none | none | none |
| 4 | 1 to 4 | none | none | none |
| 8 | none | none | none | all \(n^3\) to \((2n)^3\) |
| 9 | 364 to 3276 | none | none | none |
| 27 | none | none | none | all \(n^3\) to \((3n)^3\) |

The tetrahedral column is Euler's result, using the complete [coefficient 2](https://bmatschke.github.io/solving-classical-diophantine-equations/thue-mahler-equation/thueMahler_1_0_0_2_m1_n6.txt) and [coefficient 3](https://bmatschke.github.io/solving-classical-diophantine-equations/thue-mahler-equation/thueMahler_1_0_0_3_m1_n6.txt) tables of von Känel and Matschke. The cube column is unique factorization. This comparison concerns multiplication, not additive Pollock covering, and makes no claim about the icosahedral column.

## A signed primitive remainder

For \(F(x)=c x^3+e x\), with nonzero integer \(c,e\), write \(F(A)=tF(B)\), \(A=gu\), \(B=gv\), \(\gcd(u,v)=1\), and \(R=t v^3-u^3\). Then
\[
cRg^2=e(u-tv),\qquad R\mid e(t^3-t).
\]
Indeed \(R\mid e(u-tv)\); cube that congruence in the form \(eu\equiv etv\), or use \((u-tv)(u^2+utv+t^2v^2)=u^3-t^3v^3\) to derive \(R\mid e(t^3-t)v^3\), then \(\gcd(R,v)=1\). For \(t>1\) a positive solution has \(R\ne0\), since \(R=0\) would force both \(u/v=t^{1/3}\) and \(u/v=t\). The two solid families use \(c=1,e=-1\) (tetrahedral, using centered indices) and \(c=2,e=1\) (octahedral).

For \(O_A=tO_B\), monotonicity and \(O_{tB}>tO_B\) give \(B<A<tB\), so \(R<0\). Check \(t=q\) directly by taking \((x,y)=(-u,v)\) in the coefficient-\(q\) table. For \(t=q^2\) take
\[
(x,y)=(qv,-u)/h,\quad h=\gcd(qv,u)\in\{1,q\},\qquad x^3+qy^3=qR/h^3.
\]
The prime support remains inside the first six primes for \(q=2,3\), because \(R\mid t^3-t\). To reconstruct, take each table pair with opposite signs, normalize to the indicated signs, try each \(h\), and discard nonintegral or noncoprime coordinates. Filter \(v<u<tv\), \(R<0\) and divisibility. The resulting primitive candidates and squared scales are:
- \(t=2\): none.
- \(t=3\): \((u,v)=(3,2)\), \(g^2=1/2\).
- \(t=4\): \((8,5),(2,1)\), \(g^2=1/2,1/4\).
- \(t=9\): \((3,1)\), \(g^2=1/6\).

None is an integral square. The sign filter is essential: the same complete tables give nonempty tetrahedral answers, because there \(R\) has the opposite sign and the scale is different.

## A direct cutoff for cube multipliers

For octahedral \(O_A=q^3 O_B\), one has \(A>qB\), since \(O_{qB}<q^3O_B\). Hence
\[
6q^2B^2 < 2(A^3-q^3B^3)=q^3B-A<q^3B,
\qquad B<q/6.
\]
This proves the entries for \(q=2,3\) without any table, and bounds possible octahedral indices for every integer \(q\ge2\). The analogous tetrahedral relation in centered indices gives \(A<qB\), with \(B\le\lfloor q/3\rfloor\) for \(q\ge3\): use \(q^3B^3-A^3\ge 3q^2B^2-3qB+1>0\) and \(q^3B-A<q^3B\) to get \(3B<q+3/q\). These are bounds on the smaller index, not universal nonexistence for all cubes.

## The dodecahedral residue slice

In centered coordinates \(F(x)=(x^3-x)/6\) one has
\[
D_n=F(3n-1)=T_{3n-2}.
\]
Thus a dodecahedral multiplier must be a tetrahedral multiplier with **both** centered indices \(2\bmod3\). The tetrahedral pairs at ratios \(2,4,9\) have centered indices \((4,5),(2,3),(13,27)\), in increasing order; none passes the joint residue test. The relation also identifies two asymmetric transitions: at ratio \(2\) the output 20 is dodecahedral and the input 10 is not; at ratio \(4\) the input 1 is dodecahedral and the output 4 is not.
