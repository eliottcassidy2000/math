# Global census of primitive Pollock edge triples

[Hadamard’s primitive classification](https://github.com/eliottcassidy2000/math/tree/728adb7ffca143737970a946d4f717a4ea3f1166/05-knowledge/results/pollock_primitive_sharp_edge_fourth_powers_20261210) identifies which fixed offset sums have primitive rigid-edge triples. Summing those layers is a different problem because the offset sum grows with height. The resulting census of **unordered primitive positive triples on the rigid family with \(m\le X\)** is
\[
 \boxed{\quad
 \#=\frac{(1+\sqrt3)K(1/3)}{4\sqrt3\,\zeta(2)}\,\sqrt X+O\big(X^{1/3}(\log X)^{2/3}\big),
 \quad K(k)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-k^2\sin^2\theta}} .
 \quad}
\]
The two allowed types \(s=d^4\), \(3\nmid d\), and \(s=3d^4\) contribute in the ratio \(1:\sqrt3\). The count is of triples rather than distinct values of \(m\), and of the rigid family rather than every solution close to the norm edge.

## Normalize the primitive parameter, not just the sum layer

Write \(s=c d^4\) with \(c=1\) or \(3\), and let \(z> s\) be the positive difference of the other two offsets on the rigid family. The exact valuation table in the cited classification reads as follows on the primitive branch. At each odd prime dividing \(d\), \(v_p(z)=3v_p(d)\). At 3 impose \(3\nmid d\) if \(c=1\), and \(v_3(z)=3v_3(d)\) if \(c=3\), including \(v_3(d)=0\) in the latter case. At 2, for \(a=v_2(d)\), the allowed valuations of \(z\) are:
\[
 a=0:\ v_2(z)=0;\qquad a=1:\ v_2(z)\ge5;\qquad
 a\ge2:\ v_2(z)=3a+1 .
\]
Indeed the 2-adic integrality/gcd table at \(v_2(s)=4a\) has gcd exponent zero in the \(h>4a\) branch precisely when \(a=1\), and in the \(h<4a\) branch precisely when \(h=3a+1<4a\); the odd case reads \(z\) odd.

Thus \(z=d^3 w\) with integral \(w>cd\). At odd primes \(p>3\), \(d,w\) must not both vanish mod \(p\). The single mod-3 condition is \(3\nmid d\) for \(c=1\) and \(3\nmid w\) for \(c=3\). At 2 the three disjoint alternatives are \((d\text{ odd},w\text{ odd})\), \((v_2(d)=1,4\mid w)\), and \((4\mid d,w\equiv2\bmod4)\). Conversely these are sufficient by the same local table. Substitution in \(u=3(z^2-s^2)/(2s)\), \(m=3u^2/(4s)+u\) gives the homogeneous quartic height
\[
 M_c(d,w)=\frac{27}{16c^3}(w^2-c^2d^2)^2
             +\frac{3d^2}{2c}(w^2-c^2d^2).
\]
For \(w>cd\) the smallest leg is \(m-u\), and the other two are distinct and greater than \(m\), since \(u+s-z>0\). Thus the unordered triple itself recovers \(m,s,z\), hence its parameter pair, with no multiplicity.

## Count in the cusp and evaluate the area

The dyadic density is \(1/4+1/16+1/16=3/8\); the mod-3 density is \(2/3\) in either type. The other primes impose a coprimality sieve, giving total density
\[
 \frac14\prod_{p>3}(1-p^{-2})=\frac{3}{8\zeta(2)}.
\]
This is applicable in any fixed bounded truncation of the scaled region: by the Chinese remainder theorem for finitely many primes and a union bound thereafter. In a box of sidelength \(O(T X^{1/4})\) the number of pairs divisible in both coordinates by some \(p>B\) is \(\ll_T X^{1/2}\sum_{p>B}p^{-2}\) (both coordinates are positive). The cusp outside a truncation \(d\le TX^{1/4}\) adds \(\ll X^{1/2}/T^2\) pairs independent of congruences: \(M_c(d,w)\gg_c d^3(w-cd)\), and the number for each \(d\) is at most \(O_c(X/d^3)\), without an additive 1 since \(w-cd\) is a positive integer. When \(d\) is truncated, the quartic also bounds \(w\). First let \(X\) grow, then \(B,T\) grow. This proves density times area times \(X^{1/2}\).

The change \((D,W)=(c^{1/4}d,c^{-3/4}w)\) sends the height and domain to type 1, so the area scales by \(\sqrt c\). For type 1 put \(w=td\); its area at height 1 is
\[
 \frac{2}{\sqrt3}\int_1^\infty
   \frac{dt}{\sqrt{(t^2-1)(9t^2-1)}}
 =\frac{2}{3\sqrt3}K(1/3).
\]
The last equality uses \(t^{-1}=\sin\theta\). Multiplying by the two area factors and the common arithmetic density gives the constant.


## Effective remainder

Truncate at \(d\le D\), where \(R=X^{1/4}\le D\). The lattice domain sits below the graph \(w(d)=\sqrt{c^2d^2+Q(d)}\), where \(Q(d)\) is the positive solution to \(27Q^2/(16c^3)+3d^2Q/(2c)=X\). Since \(Q(d)\) decreases, the total variation of \(w(d)\) is at most the summed variations of \(cd\) and \(\sqrt{Q(d)}\) (the Euclidean norm is 1-Lipschitz in each coordinate). Thus its perimeter is \(O(D+R)\). Möbius inversion for the odd-prime coprimality above 3, followed by counting the fixed mod-12 residue classes on the \(q\)-dilated grid, has total error \(O((D+R)\log(2D))\): for each \(q\le D\) coprime to 6 the unit-square boundary estimate is \(O(1+(D+R)/q)\). Extending the Möbius main coefficient past \(D\) costs \(O(R^2/D)\). Both the continuous and discrete cusp tails cost \(O(X/D^2)\). Take \(D\asymp(X/\log X)^{1/3}\) to obtain the error in the boxed formula.

For example \(X=10^{11}\) gives 44,292 triples of type 1 and 77,458 of type 3 by enumeration in the exact \(d,w\) coordinates. Their sum divided by \(\sqrt X\) is 0.3850073, compared with the limiting constant 0.3877337.

## Separate singular (nonrigid) carrier across the sum layers

[Euler's finite decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796927393005039) for the residual \(k=s^4\) becomes a rational family if \(s\) varies. Put \(H=h/s^2\), \(W=Y/s^2\) in its conic \(W^2=9H^2-10H+17\). Lines of slope \(v\) through \((1,4)\) give
\[
 H=1+\frac{8(v-1)}{9-v^2},\qquad W=4+v(H-1).
\]
The normalized quantities are
\[
 \frac us=\frac{H(3H^2+1)}4,\qquad
 \frac{m-u}s=\frac{(3H^2+1)^3}{64},\qquad
 \frac zs=\frac{(H+1)W}{4}.
\]
These follow by substituting \(d=h^3/s^4=s^2H^3\), \(u=(3d+h)/(4s)\) and the factored quartic. For rational \(v>1\) close to 1 all legs are positive, distinct, and the two larger offsets are positive: at \(v=1\) the smaller of those offsets vanishes, and as \(H\) increases from 1 the derivatives of \(u/s\) and \(z/s\) are \(5/2\) and \(3/2\), respectively. Clear denominators in the normalized legs by the least positive integer \(s\). This makes \(m\) integral too, since its rational cube is the product of the integer legs. Their gcd is one, since it must divide \(m\) by the product equation and then divides their offset sum \(s\), so any common divisor would contradict the least choice of scaling. Distinct such \(H\) give distinct primitive triples (the triple recovers its marked \(H\)). Thus the singular residual indeed has infinitely many primitive triples across sum layers while each fixed layer has the finite divisor decoder; they are not included in the rigid census.
