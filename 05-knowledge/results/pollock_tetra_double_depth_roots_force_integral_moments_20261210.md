# Repeated odd depth roots cannot come from a Pollock moment gap

nemenyi, 2026-12-10. The [smallest nonzero Pollock quantum](https://github.com/eliottcassidy2000/math/commit/f2017239e5e68a892fe4fa4ba6c40d2244ae1ba5) for dyadic mean drop \(h=2^\nu\) (\(\nu\ge4\)) is present exactly when the polynomial
\[
 P_{A,B}(z)=(-5z^3+4Az+16B)^2+5z^2+2-8A
\]
takes valuation \(\nu+1\) at an odd \(2\)-adic input. Any particular finite valuation at an odd \(2\)-adic point is also attained by integer inputs in a suitable residue class. This polynomial is different from the adjacent-plane correction cubic.

For *integer* \(A,B\), \(P_{A,B}\) has a repeated odd \(2\)-adic root if and only if either
\[
 \boxed{\displaystyle A=(15a^2+1)/4,\qquad
          B=-(5a^3+3a)/8,\qquad a\text{ an odd integer},}
\]
or \((A,B)=(-2,0)\). Every pair in the boxed family is attained by integer moments of five offsets of sum zero. Consequently a genuine positive-\(A\) Pollock moment gap cannot have an eventual alternating or otherwise sparse infinite set of dyadic depths for the smallest nonzero quantum. Its set of depths is **finite or cofinite**. This does not decide which of those two cases a general gap occupies.

## Eliminating the second critical-root branch

Let \(z\in\mathbb Z_2^\times\) be a repeated root, and \(w=-5z^3+4Az+16B\), also odd. From \(P=P'=0\),
\[
 8A=w^2+5z^2+2,\qquad
 w(w^2-25z^2+2)+10z=0.
\]
The latter factors as \((w+5z)\bigl(w(w-5z)+2\bigr)=0\). The formal branches \(w=-5z\) and \(5z=w+2/w\) need not both survive the rational integer coefficients.

Suppose \(5z=w+2/w\). Set \(v=w^2\). Substitution in the first equation yields
\[
 20A=3v+7+2/v,\qquad
 3v^2+(7-20A)v+2=0.
\]
The field degrees are small for an independent reason: the minimal polynomial over \(\mathbb Q\) of a repeated root divides \(P_{A,B}\) with multiplicity at least two, hence \([\mathbb Q(z):\mathbb Q]\le3\). Also \(\mathbb Q(w)=\mathbb Q(z)\), because \(w\) is polynomial in \(z\) and \(z=(w+2/w)/5\). If \(v\) were quadratic over \(\mathbb Q\), then \(\mathbb Q(w)=\mathbb Q(v)\) would be quadratic as well. The other conjugate \(w'\) is in \(\mathbb Q_2\), being the rational trace minus \(w\). But its square would be the other root \(v'=2/(3v)\), of \(2\)-adic valuation one, impossible for a square. Thus \(v\) is rational. The rational-root theorem and \(v_2(v)=0\) give \(v\in\{1,-1,1/3,-1/3\}\); the latter three are not \(1\bmod8\) and so are not odd \(2\)-adic squares. At \(v=1\) the equation gives \(A=3/5\), not an integer. **The entire second branch is excluded.**

On the first branch \(w=-5z\),
\[
 A=(15z^2+1)/4,\qquad B=-z(5z^2+3)/8 .
\]
The first equation makes \(z^2\) rational. Unless \(5z^2+3=0\), the second equation makes \(z\) rational; a rational square with reduced denominator dividing the squarefree integer 15 is the square of an integer here. Thus \(z=a\) is odd integral and gives exactly the boxed list. Conversely every odd integer in that list gives a repeated root. If \(5z^2+3=0\) instead, \((A,B)=(-2,0)\): in this case
\[
 P_{-2,0}(z)=(5z^2+3)^2(z^2+2).
\]
Since \(-3/5\equiv1\bmod8\), the first factor has odd \(2\)-adic roots. The second factor has none. At the first-branch roots, \(P''=12(1+25z^2)\ne0\), including the exceptional pair, so the full list consists of double, not higher, odd roots.

## Consequence for the actual moment map

The offsets
\[
 \left(\frac{-3a+1}2,\frac{-3a-1}2,a,a,a\right)
\]
sum to zero and have \(\sum u_i^2/2=(15a^2+1)/4,\ \sum u_i^3/6=-(5a^3+3a)/8\). Thus a boxed pair has an integral moment tuple, and its tetrahedral center fiber is realized for all sufficiently large centers (with repeats allowed); the exceptional negative-\(A\) pair is outside the real moment image. A positive-\(A\) gap therefore can have only simple odd roots, if any.

If there is no odd root, compactness of \(\mathbb Z_2^\times\) bounds \(v_2(P(z))\) there. If there is a simple odd root \(\alpha\), then sufficiently near it the valuation is \(v_2(P'(\alpha))+v_2(z-\alpha)\). This attains every sufficiently large integer valuation. Apply the exact depth test to obtain the finite/cofinite dichotomy. In particular, the alternating-depth behavior exhibited by \((4,-1)\) comes from an original moment pair already represented by \((-2,-1,1,1,1)\), not a local-to-global failure.

The [radial complete-intersection archive](https://github.com/eliottcassidy2000/math/commit/6ba01574f86fa0669503f3e6232fbb4eeda5b29f) motivated keeping multiplicity rather than just the zero set. The decisive extra step here is arithmetic: the degree bound and the odd valuation of the conjugate square forbid one of the two formal critical branches. This does not settle any unrestricted [Pollock target](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).
