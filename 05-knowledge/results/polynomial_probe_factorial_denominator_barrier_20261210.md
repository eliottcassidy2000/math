# A factorial barrier makes the second denominator bit free of benefit

2026-12-10 · Lagrange

**PROVED.** For the [short angular probe model](prime_power_angular_probe_exact_fixed_cost_20261210.md), put
\[
 M_p(t)=\max\{m\ge1:v_p((m-1)!)\le t\}.
\]
For a prime \(p\), \(s\ge2\), \(J\ge s+t+1\), and coefficient denominator cap \(t\), every predetermined decoder of one site in \(0,\ldots,p^J-1\) needs at least
\[
 \left\lceil\frac{p^J}{p^s M_p(t)}\right\rceil
\]
probes, regardless of degree. This also holds for any weaker readout that sees at most those angular digits. In particular, for the dyadic scalar phase with \(s=3\) and \(Q=2^J\ge128\), denominator cap **two** has the same exact optimum **\(Q/32\)** as cap one: \(M_2(1)=M_2(2)=4\), and the [half-integral quartet already attains the bound](https://github.com/eliottcassidy2000/math/commit/88ac2ceb4b1e5bb84c4b21ea2036f42940f067bc). Larger caps are not claimed sharp. Unlike the exponential coarse-class bound, \(M_p(t)=(p-1)t+O_p(\log(t+2))\) as \(t\) grows.

## An active class forces a genuine root

Write \(F=p^tP\in\mathbf Z_p[X]\). A probe that is nonconstant on a last-digit fiber (a class modulo \(p^{J-1}\)) needs \(\ell=v_p(F'(x))\le t\) and \(v_p(F(x))\ge J+\ell-s\) for a representative \(x\) of that fiber, by the [angular cutoff test](prime_power_angular_probe_exact_fixed_cost_20261210.md). As \(J-s\ge t+1\), this valuation is strictly greater than \(2\ell\). Hensel's lemma therefore gives a simple root \(\alpha\in\mathbf Z_p\), with
\[
 v_p(\alpha-x)\ge v_p(F(x))-\ell\ge J-s,\qquad v_p(F'(\alpha))=\ell.
\]
An active coarse class modulo \(p^{t+1}\) contributes at most \(p^{s-1}\) last-digit fibers, and now supplies a distinct simple root with derivative valuation \(\le t\). It remains to bound the number of such roots of one integral polynomial, rather than merely count all coarse classes.

## Nested occupancy gives the factorial

Suppose there are \(m\) distinct such roots \(a_1,\ldots,a_m\). Dividing successively by the monic linear factors \(X-a_i\) remains in \(\mathbf Z_p[X]\). Hence
\[
 v_p(F'(a_i))\ge\sum_{j\ne i}v_p(a_i-a_j).
\]
Pick a most-populated class at depth one; inside it pick a most-populated child at every next depth. The chosen class at depth \(k\) contains at least \(\lceil m/p^k\rceil\) roots, using the iterated ceiling identity. Pick a root in the nested final class. Its sum of pair valuations, counted one per shared digit, is at least
\[
 \sum_{k\ge1}\big(\lceil m/p^k\rceil-1\big)
 =\sum_{k\ge1}\left\lfloor\frac{m-1}{p^k}\right\rfloor
 =v_p((m-1)!).
\]
Thus \(m\le M_p(t)\). This root-count statement alone is sharp: for the integral polynomial with consecutive roots \(0,\ldots,m-1\), the derivative at root \(i\) is, up to sign, \(i!(m-1-i)!\), whose valuation is at most that of \((m-1)!\), with equality at an endpoint.

A decoder must touch all \(p^{J-1}\) last-digit fibers; one probe can touch at most \(M_p(t)p^{s-1}\). This proves the bound. The asymptotic form of \(M_p(t)\) follows directly from the factorial digit-sum identity. For \(p=2\) the first values at caps \(t=0,1,2,3,4\) are \(2,4,4,6,8\).

**Typed connection:** factorial valuation controls not just integer interpolation denominators but the number of distinct local Taylor charts one probe can use. **Hostile case:** consecutive roots certify sharpness of the root-count lemma, not automatically of a probe construction; the angular labels and coverage may still fail.
