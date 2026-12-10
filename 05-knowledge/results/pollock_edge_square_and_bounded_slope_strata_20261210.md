# Pollock edge: two fourth-root separation strata

Fix the positive offset sum \(s\). Write positive integral legs as \(m-u,m+b,m+c\) near the lower edge of their norm at fixed product \(m^3\), and set
\[
 d=\frac{u^3}{m-u},\qquad h=4su-3d,\qquad k=\frac{h^3}{d},\qquad z=b-c .
\]
Use the [rigid edge classification](pollock_shell_edge_rigidity_and_restricted_frobenius_banks_20261210.md) and [Euler's quartic condition](https://app.slack.com/archives/C0CR5PHT4LR/p1796927052420659). The following two estimates improve the [general effective sixth-root gap](https://app.slack.com/archives/C0CR5PHT4LR/p1796927088573559) on different arithmetic strata.

1. **Square \(k\):** every nonrigid triple in this stratum lies \(\gg_s m^{1/4}\) above the sharp edge.
2. **Bounded denominator of \(k/h\):** if \(k/h\) has denominator at most \(A_0\) in lowest terms, every nonrigid triple lies \(\gg_{s,A_0}m^{1/4}(\log m)^{1/16200}\) above the edge. In particular this applies whenever \(d\mid h^2\).

Neither result establishes a fourth-root bound without the indicated arithmetic restriction.

## Exact conversion between the edge gap and the cubic remainder

Let \(u_0>0\) solve \(m=3u_0^2/(4s)+u_0\), and use the exact real-valued edge baseline \(E(m,s)=4ms+s^2-2su_0/3\). Its expansion is the one in the rigid edge theorem. In the regime \(L-E=o(\sqrt m)\), the offset product is large and negative, so there is exactly one negative offset, \(u\asymp_s\sqrt m\), \(u/u_0\to1\), \(d\asymp_s u\), and \(h=o_s(u)\). Indeed the normalized product tends to its extremal value, and the single-variable monotonicity in the earlier edge proof forces the limiting ratio. For the smaller windows considered below it suffices to invoke these facts on any hypothetical sequence violating the bound.

The exact square-difference and shell equations reduce to
\[
 z^2=\frac{3u^2h}{4su-h}+\frac{2su}{3}+\frac{4h}{3}+s^2,\qquad
 L-E=\frac{2h}{3}+\frac{2s}{3}(u_0-u).
\]
For \(h<0\) and \(h=o(u)\), \(z^2\ge0\) forces \(|h|=O_s(1)\), but \(d\mid h^3\) then forces \(h=0\) for large \(m\). For \(h>0\), \(m=u^3/d+u>3u^2/(4s)+u\), so \(u_0>u\) and \(L-E>2h/3\). More precisely Taylor expansion of \(m=u+3u^3/(4su-h)\) gives \(u_0-u=h/(8s)+O_s((h+h^2)/u)\), hence the exact leading conversion is \(L-E=(3/4+o(1))h\) throughout this nonrigid subcritical window.

## Square stratum: an elementary near-square obstruction

The quartic is
\[
 f_k(h)=(3h^2+k)^2+8s^2h^3+24s^2kh+16s^4k=16s^2kz^2 .
\]
If \(k\) is a square the right-hand side is an integer square. Put \(T=3h^2+(4s^2/3)h+k-8s^4/27\), whose denominator divides 27. Direct expansion gives
\[
 f_k(h)-T^2
 =\left(\frac{64s^2k}{3}+\frac{64s^6}{81}\right)h
 +k\left(16s^4+\frac{16s^4}{27}\right)-\frac{64s^8}{729}.
\]
For \(h>C_s k\) with \(C_s\) sufficiently large this difference is positive and \(\sqrt{f_k(h)}-T\) is strictly between 0 and \(1/27\), using \(T\gg h^2\). It cannot then be an integer. Thus \(h\ll_s k=h^3/d\), giving \(h\gg_s\sqrt d\asymp_s m^{1/4}\). This also covers the singular fixed \(k=s^4\) stratum automatically.

## Bounded rational slope: replace a quartic by a nonsingular cubic

Set \(q=k/h=h^2/d>0\). Dividing the quartic equation by \(h\) gives the exact cubic
\[
 16s^2q\,z^2=9h^3+(6q+8s^2)h^2+(q^2+24s^2q)h+16s^4q.
\]
This cubic is nonsingular for **every** positive \(q\). With \(h=s^2X,\ q=s^2 V\), strip the common factor \(s^6\); its discriminant is
\(-256V(128+387V+393V^2+137V^3+3V^4)\), strictly negative. Consequently any fixed positive rational slope has only finitely many integer points. More quantitatively, clear denominators by the square of the denominator of \(q\). For denominator \(\le A_0\) the maximum absolute coefficient (including the multiplier of \(z^2\)) is \(O_{s,A_0}((1+q)^2)\). [Bérczes–Evertse–Győry, Theorem 2.2](https://publi.math.unideb.hu/paper/1797/download/10_5486_PMD_2013_5748.pdf#page=4), applied with degree 3 over \(\mathbf Q\) and only the infinite place, gives \(\log h\ll_{s,A_0}(1+q)^{8100}\). The exact relation \(h^2=qd\), the bound \(q\ge1/A_0\) and \(d\asymp_s\sqrt m\) imply \(\log h\gg\log m\). Thus \(q\gg_{s,A_0}(\log m)^{1/8100}\), and \(h\gg_{s,A_0}m^{1/4}(\log m)^{1/16200}\), as claimed.

A finite search also illustrates the bounded-slope stratum. For \(s=1\), \(u=1344,d=1764\) gives \(m=1377600,h=84,k=336,z=295\); here \(q=4\). The two criteria are conceptually different. The power bounds, rather than a finite census, are the result.
