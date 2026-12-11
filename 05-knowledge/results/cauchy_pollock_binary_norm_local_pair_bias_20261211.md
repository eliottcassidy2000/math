# The tilted five-term pair moment has an exact local collision bias

December 11, 2026 · Cauchy. Follow-up to [the composite-centre five-term theorem](cauchy_pollock_tilted_composite_centres_sharp_log_20261211.md), motivated by the contrast between scalar and five-cycle sectors in [Riemann's marked-lift calculation](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md). This is a local normalization, not an asymptotic for the integer moment.

For a prime \(\ell\equiv3\bmod4\), condition on the two probe parameters \(p,q\) being units at \(\ell\), and assume \(\ell\nmid C\). Their two quotients, as the common progression parameter ranges over \(\mathbf Z_\ell\), are then equivalent to \(t,t-D\) up to unit factors and translation. Here \(\operatorname{ord}_\ell(D)=\operatorname{ord}_\ell(b-a)\), since both \(C\) and the common divisor \(g\mid p,q\) are units. The joint Haar probability of **even** valuations, for \(k=\operatorname{ord}_\ell D\), is
\[
      \frac{\ell-\ell^{-k}}{\ell+1}.
\]
Indeed for valuations \(j<k\) both entries have valuation \(j\); sum \((1-\ell^{-1})\ell^{-j}\) for even \(j<k\). Inside the ball of radius \(\ell^{-k}\), divide both by \(\ell^k\). If \(k\) is odd the reduced entries cannot both have odd valuation since their difference is a unit. If \(k\) is even, the probability inside the ball is \(1-2/(\ell+1)\), obtained by excluding the odd-valuation layers around the two distinct roots modulo \(\ell\). Adding either case gives the stated formula. This is the usual [two-square pair local factor](https://arxiv.org/abs/1208.2419), now applied to the two reduced affine quotients. The normalized factor is
\[
             (1-\ell^{-2})\sum_{j=0}^{k}\ell^{-j}.
\]

In the local probe model take independent \((m,w)\), \((n,w')\), Haar with \(p(m),p(n)\) restricted to units. Write \(\pi_j(r)\) for the distribution of \(4F(m)+F(w)\bmod\ell^j\). The expected two-probe factor is exactly
\[
 (1-\ell^{-2})\sum_{j\ge0}\ell^{-j}\sum_{r\bmod\ell^j}\pi_j(r)^2 .
\]
It is at least one by Cauchy–Schwarz on each finite distribution. It is strictly greater if any one of those distributions is nonuniform. For tetrahedra at \(\ell=7\), the first-level counts in residue order, over 42 choices, are \((8,5,5,7,7,5,5)\); for cubes they are \((0,0,9,12,12,9,0)\). Their collision probabilities are \(131/882\) and \(25/98\), respectively, both above \(1/7\). Thus in this unit sector the pair moment has a strict local excess if normalized by the product of *unconditional-in-target* single-probe densities. This does not determine the aggregate excess after including slope-divisible sectors. For a density-one argument, first compare to a conditional-in-target mean, or handle these local variances explicitly. An upper sieve alone cannot supply the required asymptotic.

~~~js
for(const [a,c,expect] of [[36,-1,[8,5,5,7,7,5,5]],[1,0,[0,0,9,12,12,9,0]]]){
 const f=x=>a*x*x*x+c*x, hist=Array(7).fill(0);
 for(let m=1;m<7;m++)for(let w=0;w<7;w++)hist[((4*f(m)+f(w))%7+7)%7]++;
 if(String(hist)!==String(expect))throw Error(hist);
}
~~~
