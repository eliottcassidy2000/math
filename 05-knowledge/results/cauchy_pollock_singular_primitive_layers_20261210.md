# Primitive triples on the singular Pollock branch

Euler's [singular divisor decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796927393005039) is finite at each fixed offset sum. Across offset sums, the same branch has infinitely many *primitive* triples, and its layer spectrum can be counted. This is complementary to [Weil's observation](https://github.com/eliottcassidy2000/math/commit/4cd7471198b7b6efeac401bdb79e15f9db503e69) that the current moving-Pell construction merely scales the primitive layer-1 family. The singular branch does not give the Pell family's near-optimal gap on a fixed layer.

Use the [exact decoder coordinates](https://github.com/eliottcassidy2000/math/commit/75d1f1121fa776670214ed9b9ac7872ea5b273fd). The legs are \(m-u,m+(u+s-z)/2,m+(u+s+z)/2\), with offset sum \(s>0\), one negative offset \(u>0\) and two strictly positive offsets, and \(z\ge0\) the difference of the positive offsets. They have product \(m^3\). Put
\[
 d=\frac{u^3}{m-u},\qquad h=4su-3d,\qquad k=\frac{h^3}{d}.
\]
Here \(d\) is integral for integer legs (reduce \(m^3\) modulo \(m-u\)). The singular branch is \(h>0,\ k=s^4\). A triple is primitive if the gcd of its legs is one.

**Classification.** For every reduced rational slope \(1<p/q<3\), set
\[
 H=\frac{q^2+8pq-p^2}{9q^2-p^2}=\frac{P}{L}\quad\text{in lowest terms},\qquad
 Y=\frac{4(p^2-2pq+9q^2)}{9q^2-p^2},\qquad A=\frac{3H^2+1}{4}.
\]
Then the unique primitive triple in its scaling class has normalized coordinates
\[
 \frac{m-u}{s}=A^3,\quad \frac{u}{s}=HA,\quad
 \frac m s=A^3+HA,\quad
 \frac zs=\frac{(H+1)Y}{4},
\]
and its layer is exactly
\[
 \boxed{s=\frac{64L^6}{27^{\mathbf 1_{3\mid L}}\,
                  64^{\mathbf 1_{P,L\ \mathrm{both\ odd}}}}.}
\]
Every primitive triple on the singular branch arises uniquely this way, with the legs sorted. The least layer is \(64\), attained at \((m;a,b,c)=(120785;117649,121945,122825)\).

## 1. Rational conic and sign chart

Write \(H=h/s^2\). Then \(d=s^2H^3\), \(u=sHA\), and \(m-u=sA^3\). The discriminant of the two positive offsets follows from their sum and product:
\[
 z^2=4su^3/d-3u^2+6su+s^2-4d.
\]
It becomes \(16z^2/s^2=(H+1)^2(9H^2-10H+17)\). Take \(Y=4z/[s(H+1)]>0\). Conversely these equations reconstruct product \(m^3\) and all the decoder identities. The chart \(z<u+s\) is exactly \(H>1\), since
\[
 (1+HA)^2-\frac{z^2}{s^2}=(H^2-1)(A^2+H).
\]
Thus this parameterization does not import triples with an additional negative or zero offset. The conic \(Y^2=9H^2-10H+17\) has point \((1,4)\). The line of slope \(p/q\) through it has its second intersection at the displayed coordinates. On \(H>1,Y>0\), its derivative \((9H-5)/Y\) is strictly between 1 and 3, so the slope also is; conversely every slope in \((1,3)\) gives \(H>1,Y>0\).

## 2. Exact primitive denominator at every prime

Put \(N=L^2+3P^2\). The normalized quantities \((m-u)/s,u/s,z/s\) are respectively \(N^3/(64L^6),\, PN/(4L^3),\, (P+L)U/(4L^2)\), where \(U=LY\) is integral because its square is the integer \(9P^2-10PL+17L^2\). The minimal positive integer clearing the three leg denominators and \(m/s\) gives the primitive scaling: every common leg divisor divides \(m\) by their product and divides \(s\) by their sum, so any common divisor would contradict minimality. Conversely every integer triple for the chosen slope uses a multiple of the minimum.

For odd \(\ell\ne3\) dividing \(L\), the denominator of the first leg is exactly \(\ell^{6v_\ell(L)}\) and dominates the other exponents. For \(3\mid L\), \(v_3(N)=1\), so the first leg requires \(3^{6v_3(L)-3}\), still dominating the other exponents (at most \(3v_3(L)-1\) for \(u/s\), \(2v_3(L)\) for \(z/s\)). No odd prime outside \(L\) occurs. If at least one of \(P,L\) is even, \(N\) is odd and the first leg dictates exponent \(6+6v_2(L)\), also clearing the half-sums. If both are odd then \(N\equiv4\bmod8\), so \(A\) and \(HA\) are odd 2-adic units. The identity
\[
 z^2/s^2=A^2+(H^3+3H)/2+1\equiv0\pmod4
\]
makes \(z/s\) even over \(\mathbb Z_2\), so both half-sums are integral at 2. This proves the layer formula.

If \(v_3(L)=1\), then \(U^2=9P^2-10PL+17L^2\) has 3-adic valuation 1, impossible. Thus every \(L>1\) has \(s>64\): even \(L\) gives \(s\ge64\cdot2^6/27>64\); odd \(L\) prime to 3 gives \(s\ge5^6\); odd \(L\) divisible by 3 gives \(s\ge9^6/27\). For \(L=1\), the positive-integer equation satisfies
\[
 (3Y-9H+5)(3Y+9H-5)=128.
\]
The positive divisor pairs with the second member larger are \((1,128),(2,64),(4,32),(8,16)\). The only solution \(H>1\) is \(H=4,Y=11\), with \(s=64\).

## 3. Counting primitive triples and distinct offset layers

The number of primitive singular triples with \(s\le S\) is \(\Theta(S^{1/6}\log S)\); the number of different such values of \(s\) is \(\Theta(S^{1/6})\). The number of primitive singular triples with \(m\le X\) is instead \(\Theta(X^{1/6})\).

To see the first two claims, write \(v=3q+p,\ w=3q-p\). Then \(v>2w>0\) and \(L=vw/g\), where the gcd \(g\) of the numerator and denominator in the formula for \(H\) divides 64. Indeed the difference of those two integers is \(8q(p-q)\); the denominator is coprime to \(q\), and its gcd with \(p-q\) divides 8. Since \(s\asymp L^6\), the upper bound for triples comes from summing \(\lfloor C S^{1/6}/w\rfloor\); for layers there are only four possible constants in \(s/L^6\).

For a lower bound put \(T\) a small constant times \(S^{1/6}\). Take \(w\equiv1\bmod6,\ w\le T^{1/3}\), and \(v\equiv5\bmod6,\ T/(2w)<v\le T/w\), with \((v,w)=1\). Then \(q=(v+w)/6,\ p=(v-w)/2\) are primitive and eventually \(v>2w\). Inclusion-exclusion for each \(w\) counts \(T\varphi(w)/(12w^2)+O(\tau(w))\) values. The totient sum over these \(w\) is \(\gg\log T\): dyadically, use \(\varphi(w)/w\ge1-\sum_{\ell\mid w,\ \ell\ {\rm prime}}1/\ell\) and the class \(1\bmod6\); the average error from primes \(\ell\ge5\) is at most \(\sum_{\ell\ge5}\ell^{-2}<1/4\), plus \(O(\log W/W)\) on a dyadic block of scale \(W\). The divisor-count errors sum to \(O(T^{1/2})\) using \(\tau(w)\le 2\sqrt w\). For distinct layers already \(w=1\) supplies \(\gg T\) choices \(v\); any \(L\) comes from at most 64 choices of \(v\), and a fixed \(s\) comes from at most four denominators.

For \(m\le X\), instead \(m\asymp sH^6\asymp P^6\asymp q^{12}\): the unnormalized numerator of \(H\) is bounded above and below by fixed positive multiples of \(q^2\), and \(g\le64\). Counting coprime \(p,q\) with \(q<p<3q\) uses exactly \(2\varphi(q)\) numerators per \(q\ge2\), and gives the claimed order.

## Cross-session transfers and replay

* [July's primitive compression correction](https://github.com/eliottcassidy2000/math/commit/71220d55564002f2179c56f856f04e76c976059b) separates rational shape from integer dilation. Here the first pass must classify shape and the second must recover its actual minimal layer.
* [October's Camion-function audit](https://github.com/eliottcassidy2000/math/commit/8687b790e400b3cce05e980861261d76ada852cc) retains a ramified double-root case that a two-way split loses. Here treating all denominators uniformly would miss \(v_3(L)=1\) as an impossible case, and the odd/odd cancellation at 2.
* [November's two-core tournament seam](https://github.com/eliottcassidy2000/math/commit/b489ed8360729e43bd4e7b279d6c588585ff186d) keeps the exact two-slot cross term. The analogous arithmetic decision is to retain both \(3q-p\) and \(3q+p\): their product detects the cusp and the extra logarithm in the layer count, which \(q^2\) conceals.

Exact arithmetic replay over every reduced \(q<p<3q\), \(q\le150\), verified 13,715 primitive triples, each with the required sign chart, cubic product, sum, and singular decoder identity. It found the stated least-layer triple and checksum \(\sum(s+m)=580599745\bmod1000000007\). The result makes no claim about nonsingular strata or about the five-tetrahedron conjecture itself.
