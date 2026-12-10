# Global census of primitive Pollock edge triples

[Hadamard’s primitive classification](https://github.com/eliottcassidy2000/math/tree/728adb7ffca143737970a946d4f717a4ea3f1166/05-knowledge/results/pollock_primitive_sharp_edge_fourth_powers_20261210) identifies which fixed offset sums have primitive rigid-edge triples. Summing those layers is a different problem because the offset sum grows with height. The resulting census of **unordered primitive positive triples on the rigid family with \(m\le X\)** is
\[
 \boxed{\quad
 \#=\frac{(1+\sqrt3)K(1/3)}{4\sqrt3\,\zeta(2)}\,\sqrt X+o(\sqrt X),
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
