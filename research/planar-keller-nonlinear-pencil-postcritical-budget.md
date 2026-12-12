# Nonlinear Keller pencil actions require finite critical orbits

Let \(F:\mathbb A^2_{\mathbb C}\to\mathbb A^2_{\mathbb C}\) be étale and polynomial, and let \(h=A/B\) be nonconstant in lowest terms. Suppose
\[
 h\circ F=\psi\circ h
\]
for a rational map \(\psi:\mathbb P^1\to\mathbb P^1\) of degree at least two. Unlike the [Möbius case](https://github.com/eliottcassidy2000/math/commit/cd9a9c15e4db59674a8b74942061a41bbb08a14a), the base is now allowed to ramify.

For \(p=[u:v]\), put \(H_p=vA-uB\). If \(H_p\) has an irreducible factor, call the fiber present and let \(m(p)\) be its largest component multiplicity. A fiber with \(H_p\) constant is omitted; at most one can be omitted. Let \(e_\psi(p)\) be the local degree of the base map at p. Then:

1. A present fiber maps to a present fiber, and
\[
m(\psi(p))\ge e_\psi(p)\,m(p).
\]
2. Every present critical point of \(\psi\) is strictly preperiodic to a noncritical cycle. Its entire forward orbit after the first step consists of nonreduced fibers. Thus \(\psi\) is postcritically finite, meaning all its critical points have finite forward orbit. If any critical point is periodic, it must be the unique omitted fiber, totally invariant, and in a coordinate where it is at infinity \(\psi\) is polynomial and h has constant denominator.
3. If \(D=\max(\deg A,\deg B)\), the total excess \(\sum_{p\text{ present}}(m(p)-1)\) is at most \(2D-1\), and at most \(D-1\) if B is constant. This also bounds the number of present postcritical values.

In particular no higher-degree power map \(t\mapsto t^k\), \(k\in\mathbb Z,\ |k|>1\), can be the base action: both zero and infinity are periodic critical points, as a pair or separately. If all present fibers are reduced, then a nonconstant base action must be Möbius (a rational map of higher degree has at least two distinct critical points by Riemann–Hurwitz), so the previous theorem gives invertibility in this class. In addition, the square-class test below excludes every base action of degree two. The remaining nonlinear postcritically finite cases and the general Jacobian conjecture are not decided.

## Pullbacks compare the actual multiplicities

Represent \(\psi\) by coprime homogeneous forms \([P:Q]\) of its degree. The polynomials \(P(A,B),Q(A,B)\) are coprime: a common source curve would have \(A=B=0\) along it, because P and Q have no common projective zero. Also \(A\circ F,B\circ F\) are coprime, since otherwise F would collapse a curve into the finite base locus. The rational intertwining identity therefore identifies the two polynomial pairs up to a nonzero constant. Factoring the homogeneous pullback of the linear form defining \(q\in\mathbb P^1\) gives
\[
 H_q\circ F=c_q\prod_{\psi(p)=q}H_p^{\,e_\psi(p)},\qquad c_q\ne0.
\]
Each fiber factor occurs on only one source fiber. If f is an irreducible factor of a present \(H_p\), it follows that \(H_{\psi(p)}\) must be nonconstant. Moreover f divides the pullback of exactly one irreducible factor g of this target fiber: distinct target factors pull back with no common component by quasi-finiteness. The pullback of g is reduced (étale base change of a reduced divisor). Comparing coefficients in the displayed factorization gives
\[
 \operatorname{mult}_{g}(H_{\psi(p)})=e_\psi(p)\operatorname{mult}_{f}(H_p).
\]
Choosing f of maximal multiplicity proves the inequality, and iterating gives a lower bound by the product of all local degrees seen so far.

An omitted fiber is unique if it exists, because two independent linear combinations \(v A-u B\) being constant would make A and B both constant. All preimages under \(\psi\) of an omitted value must also be omitted by the present-fiber implication. A surjective rational map therefore makes that sole point totally invariant, so it is fixed and its local degree equals the global base degree. Sending it to infinity makes B constant and \(\psi\) a polynomial there.

## The finite budget comes from one derivative numerator

Choose a coordinate derivative \(\partial_i\) for which \(J_i=B\partial_i A-A\partial_i B\) is not zero, possible because h is nonconstant in characteristic zero. If an irreducible f divides a finite fiber \(H_p=A-uB\) with multiplicity \(m\), then
\[
 J_i=B\,\partial_i H_p-H_p\,\partial_i B
\]
is divisible by \(f^{m-1}\). For the infinity fiber the same conclusion follows by applying this identity to \(B/A\) instead, which reverses the sign of the numerator. Chosen maximal factors from different fibers are coprime. Hence their total excess, even weighted by the degrees of those factors, is at most \(\deg J_i\le2D-1\). If B is constant the derivative bound is \(D-1\).

Starting from a present critical point gives \(m\ge2\) at the first image and keeps it there, so all later images lie in this finite set. A cycle along that orbit cannot contain any critical point because its multiplicity would grow by at least two each time around the cycle. This proves strict preperiodicity and the stated bound. The term postcritically finite is used in the usual rational-dynamical sense; see [Calegari, §2.1](https://msp.org/agt/2025/25-5/agt-v25-n5-p05-s.pdf#page=2).

## A stronger corollary: degree two is impossible

One may make the pencil primitive even for a nonlinear base map. As in the [Möbius argument](https://github.com/eliottcassidy2000/math/commit/cd9a9c15e4db59674a8b74942061a41bbb08a14a), the relative algebraic closure of \(\mathbb C(h)\) in \(\mathbb C(x,y)\) is a rational field \(\mathbb C(t)\). It is carried into itself by \(F^*\) (an algebraic equation over \(\mathbb C(h)\) pulls back to an equation over a subfield of \(\mathbb C(h)\)). Thus \(h=\theta(t)\) and \(t\circ F=\widetilde\psi(t)\) with \(\theta\circ\widetilde\psi=\psi\circ\theta\). Degrees of rational maps multiply, so \(\deg\widetilde\psi=\deg\psi\).

Work with t from now on and with its fiber polynomials. If all local degrees over a base value q are divisible by \(r>1\), the pullback factorization makes \(H_q\circ F\) an r-th power up to a constant. This implies that \(H_q\) is itself an r-th power up to a constant: every nonconstant target factor has a nonconstant, reduced pullback, and distinct target factors have disjoint factors on pullback. A constant fiber counts as a power as well. If two distinct values q have this property for the same r, the ratio of their two fiber polynomials is an r-th power in \(\mathbb C(x,y)\). That ratio is a Möbius coordinate in t, contradicting the relative algebraic closedness of \(\mathbb C(t)\): its r-th root is algebraic over \(\mathbb C(t)\) but cannot be in it (the ratio has a simple zero and pole there).

In particular a degree-two base map has two distinct critical points, by Riemann–Hurwitz, and hence two distinct critical values each with just one preimage of local degree two. Apply the preceding argument with r=2. This rules out **all** degree-two base actions, not just those with periodic critical points. Therefore if there is any nonconstant rational semiconjugacy of base degree at most two, the map is invertible by the Möbius theorem.

**Scope check.** The base \(t^2-1\) fails because its finite critical point 0 is periodic and infinity is already periodic critical. The base \(t^2-2\) passes the critical-orbit test with infinity omitted: \(0\to-2\to2\to2\). It would require both finite postcritical fibers to have repeated components and in the polynomial coordinate \(D\ge3\). The square-class test nevertheless excludes it, like every other quadratic base map.

Archive cues: [the exact graphic profile roof](https://app.slack.com/archives/C0CR5PHT4LR/p1797040312007119) prompted tracking possibilities under iteration rather than assuming compatibility from a convex relaxation; [singular Fermat lookahead](https://github.com/eliottcassidy2000/math/commit/3f1efcc39c13211dca5cfea4ae92e3a18901b019) suggested keeping multiplicities rather than just reduced support; [the primitive-end factorization test](https://github.com/eliottcassidy2000/math/commit/cd9a9c15e4db59674a8b74942061a41bbb08a14a) suggested retaining the sole omitted fiber as a separate boundary case.
