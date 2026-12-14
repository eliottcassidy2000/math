# Noncanonical Type II residue collisions require a large common divisor

Use the [small-divisor collision dictionary](https://github.com/eliottcassidy2000/math/blob/c9c8327df8b1542a99493fe5bc7ccd95e2b54574/research/erdos_straus_terminal_residue_width_divisor_involution_and_pell_collisions.md) for \(D=mY-1\), \(m\ge4\). A collision is encoded by two eligible divisors \(d,e<Y\) of \(Y^2\) such that \(de\equiv Y^2\bmod D\). It compares the small divisor \(d\) to the large divisor \(Y^2/e\). Eligibility is the shared-prefix condition \(d,e\equiv-Y\bmod g\), \(g=\gcd(D,L)\).

Write \(d=A u,\ e=A v,\ \gcd(u,v)=1\). Then there is a positive integer \(B\) such that
\[
 Y^2=Auv(A+BD).
\]
The canonical collisions are exactly \(A=B\). **Every noncanonical collision satisfies**
\[
 A\ge B+\sqrt{A+BD};
 \qquad\text{in particular}\qquad
 A>\sqrt{BD},\quad B^{3/2}uv<\frac{Y^2}{D^{3/2}}.
\]
Thus every eligible small divisor at most \(\sqrt D\) is immune to noncanonical collisions. For attainable prime-cofactor moduli \(D=sq\), where \(s<m\), \(q\) is prime and \(g=s\), **there are no noncanonical collisions unless \(Y^4>4D^3\)**. In particular all collisions in those lanes with \(Y\le4(m-1)^3\) are the known canonical ones.

## Integer jump normalized by the gcd

The congruence gives \(Y^2/e=d+kD\) and \(Y^2/d=e+k'D\) for positive integers \(k,k'\). Clearing denominators in both gives \(ke=k'd\), so \(k=uB,\ k'=vB\). The large divisors are \(u(A+BD)\) and \(v(A+BD)\). Let \(W=A+BD\); it divides \(Y^2\). Moreover \(\gcd(W,Y)=\gcd(A-B,Y)\) because \(D\equiv-1\bmod Y\). If \(A=B\), the large divisor for \(d\) is exactly \(mYd=(D+1)d\), the canonical rule. Otherwise
\[
 W\le \gcd(W,Y)^2\le (A-B)^2.
\]
The first inequality holds prime by prime for any divisor of \(Y^2\). Since \(B\le k< Y^2/D<D\) (using \(D>Y\)), the case \(A<B\) would give \((A-B)^2<B^2<BD<W\). Hence \(A>B\) and \(A-B\ge\sqrt W\). Now \(A>\sqrt{BD}\) and \(W>BD\) in \(Y^2=AuvW\) prove the displayed bound.

The gcd formula is also a reconstruction rule. Given positive \(A,B\) for which \(A(A+BD)\) divides \(Y^2\), split \(Y^2/[A(A+BD)]\) as a product of coprime \(u,v\). Keep only \(Au,Av<Y\) satisfying the two eligibility tests; these and only these yield the corresponding collisions. In the canonical case the rule is just \(d\mid Y/m,\ e=Y/(md)\) and the shared residue test. In particular the class of \(d=1\), when eligible, has a collision exactly when \(m\mid Y\).

## No self-pair on a fresh prime lane

If \(d=e\), the small witness programs a self-inverse residue \(p=-md\bmod D\). It must equal 1 modulo \(s\) by eligibility. If it equals 1 modulo \(q\), it equals 1 modulo \(D\), impossible by the primitive-pair criterion \(a+c\le Y+1<D\). Otherwise it equals \(-1\bmod q\), so \(md=1+jq\) with \(0<j<s\), since \(d<Y\) and \(mY=sq+1\). But \(j q\equiv-1\equiv s q\bmod m\) forces \(j\equiv s\bmod m\), contradiction. Thus \(d\ne e\) and the coprime factors obey \(uv\ge2\). The noncanonical bound gives \(2<Y^2/D^{3/2}\). Since \(D\ge(m-1)Y\), the simpler cutoff follows. On an odd Lucas square lane self-inverse is also impossible: among the lifts of \(1\bmod q\) the only involution is 1 modulo \(q^2\), which is not a terminal read.

The [Pell example at \(Y=132840\)](https://github.com/eliottcassidy2000/math/blob/c9c8327df8b1542a99493fe5bc7ccd95e2b54574/research/erdos_straus_terminal_residue_width_divisor_involution_and_pell_collisions.md) has small divisors \(d=6561,e=32805\), so \(A=6561,\ B=1,\ (u,v)=(1,5)\). The large common part is the quantity erased by treating terminal residues alone. The bound is a necessary condition for noncanonical collisions; it does not count their asymptotic frequency or resolve Erdős–Straus.
