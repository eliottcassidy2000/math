# Blowing up infinity recovers the hidden dyadic Pell chart
December 10, 2026. The [monic norm-packet gluing](https://github.com/eliottcassidy2000/math/commit/fb55249c47f0482534e17df0d8fc299b86974ebf) and [dyadic Frobenius divided difference](cyclotomic_norm_glue_frobenius_lift_classification_20261210.md) use \(K\) as chart coordinate. But a Pell observation evaluates at \(K=2Y\), where every norm value is odd. The following recovers the invisible overlap from that **same** observation coordinate, by keeping the projective boundary instead of modifying the values.

Let \(f(K)\) be either signed norm polynomial at an odd prime step, of degree \(r\), and form its homogeneous divisor in the \(Y\)-chart
\[
 D_f:\quad Z^r f(2Y/Z)=0\quad\text{on }\mathbb P^1_{\mathbb Z_2}.
\]
Both the leading and constant coefficients of \(f\) are units at 2. The latter follows because each root up to sign is \(\zeta^{-1}(1+\zeta^2)\), a cyclotomic unit. Modulo 2 the displayed homogeneous form is \(f(0) Z^r\). Thus the special fibre is entirely supported at infinity, with multiplicity \(r\); the affine \(Y\)-chart sees no root at all.

## One blow-up separates the boundary labels

Near infinity put \(z=Z/Y\). Blow up the ideal \((2,z)\) at its closed point. On the chart \(2=zv\), the strict transform has equation \(f(v)=0\): divide the total transform by \(z^r\). Here \(v=2/z=K\) gives precisely the missing monic coordinate on the exceptional projective line. On the other chart \(z=2w\), divide by \(2^r\) to get \(w^r f(1/w)=0\), the reciprocal chart. At the exceptional line the two equations miss the two coordinate endpoints because the leading and constant coefficients are units.

Consequently different prime steps, which are disjoint in the monic charts, separate after the blow-up. The two signs **at the same step** retain exactly their original dyadic overlap on the exceptional line, with labels in \(\mathbb F_2[K]/(\bar f)\). On their union the local glued algebra is the same pullback as in the monic chart. In particular the normalized Frobenius and the divided difference of its two collapsing lifts both survive after the boundary modification. They were not visible as affine zeros of \(f(2Y)\).

## The determinant budget and higher powers of two

For two monic packets \(f,g\) of degrees \(r,s\), write \(F(U,Z)=Z^r f(U/Z)\) and \(G(U,Z)=Z^s g(U/Z)\). Their binary resultant transforms by
\[
 \operatorname{Res}(F(2Y,Z),G(2Y,Z))
 =2^{rs}\operatorname{Res}(F(U,Z),G(U,Z)).
\]
One direct proof is to factor the binary forms into normalized linear factors over a splitting field: each determinant of two root forms picks up a factor 2 under the linear substitution. Thus the projective crowding in the observation chart adds exactly \(rs\) to the dyadic valuation. For distinct prime steps this is the **entire** valuation; for opposite signs at one step it is \(r^2+r\), with \(r^2\) extrinsic and \(r\) the intrinsic overlap. In the usual surface intersection interpretation, the blown-up point contributes exactly the product of divisor multiplicities \(r s\); it agrees with the direct resultant computation.

The same construction works for \(K=2^aY/Z\) with \(a\ge1\). There are \(a\) successive boundary blow-ups. In the relevant chart \(z=2w\) the next strict transform is \(w^r f(2^{a-1}/w)\); for \(a>1\) the complementary chart restricts to the unit \(f(0)\) on its exceptional part. After the last blow-up the two reciprocal \(K\) charts appear exactly as above. The resultant budget is \(a r s\) plus the intrinsic valuation. In particular each extra dyadic scale adds a *known geometric contribution*, not another missing Frobenius coordinate.

This supplies an actual arithmetic surface calculation in a bounded model over \(\mathbb Z_2\). It does not produce a global surface over a field with one element or an absolute shtuka.
