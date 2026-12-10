# Pollock collision rays: the affine square class controls the logarithm

Fix a nonzero integral direction \(d=(d_1,\ldots,d_5)\) with \(\sum d_i=0\) and all \(d_i\ne0\). Count ordered zero-sum five-tuples \(x,y\) in \([-R,R]^5\) with equal quadratic and cubic sums and \(x-y=g d\), \(1\le g\le H\). Write \(N=-\sum_i d_i^3/3\). Suppose that the ternary form
\[
q_d(w)=\sum_i d_iw_i^2,\qquad \sum_i w_i=d\cdot w=0
\]
is rationally isotropic. Then for \(R\ge2\) the count is
\[
\begin{cases}
O_d(RH), & N\prod_i d_i\ \text{is not a square in }\mathbb Q,\\
O_d(RH\log(2R)), & N\prod_i d_i\ \text{is a square, including }0 .
\end{cases}
\]
In fact on each fixed fiber \(g\) the bound is \(O_d(R\,L(R)\prod_{p\mid g}(1+4/p))\), with \(L=1\) or \(\log(2R)\) as above. This gives a log-free fixed-fiber upper bound in the nonsquare class and a sharp order, on the known logarithmic examples, in the split class. It applies to all pairs, so also to contact-free pairs. It does not sum uniformly over changing directions.

## Hyperbolic chart and a real height bound

For \(w=x+y\), the moment equations give \(q_d(w)=Ng^2\) on the indicated plane, with a parity condition that can be dropped for an upper bound. The [saturated determinant computation](https://github.com/eliottcassidy2000/math/commit/8d490e74bed076825d4c5d91afcb0c2bc93092fd) makes the form nondegenerate and gives determinant square class \(-\prod d_i\). Take a rational isotropic vector and complete its hyperbolic plane by adjusting a second vector by a rational multiple of the first to make it isotropic. The orthogonal complement has dimension one. Clearing the fixed denominators gives an injective chart
\[
UV=A t^2+B g^2,\qquad |U|,|V|,|t|\ll_d R
\]
with \(A,B\) fixed integers, \(A\ne0\). The discriminant parameter \(D=-AB\) has square class \(-N\det q_d\), hence that of \(N\prod d_i\): in coordinates \(q_d=\alpha uv+\beta t^2\) the determinant is \(-\alpha^2\beta/4\), and the product parameter is proportional to \(N\beta/\alpha^2\) up to a square.

Put \(m=|U|>0\). The real inequality \(|At^2+Bg^2|\ll_d Rm\) cuts \(t\) into at most two intervals of total length \(O_d(\sqrt{Rm})\), uniformly in \(g\). Indeed the preimage under squaring of any nonnegative interval of length \(L\) has total length at most \(2\sqrt L\). The key is to use the length of the intervals, not their distance from zero, which can be of size \(g\). Thus the count at \(m\) is at most a constant times \(\rho_g(m)(1+\sqrt{R/m})\), where \(\rho_g(m)=\#\{t\bmod m: At^2+Bg^2\equiv0\pmod m\}\). The cases \(U=0\) contribute \(O_d(R)\) per \(g\).

## A square-scaling root majorant and its average

Map \(t\bmod m\) to \(At\bmod |A|m\), an injection taking every such root to a root of \(s^2\equiv Dg^2\pmod {|A|m}\). Let \(r_g(n)\) denote the root count for this monic congruence. The following useful majorant holds at every prime, ramified primes included:
\[
r_g(n)\ \le\sum_{\substack{a\mid g,\ b\mid\operatorname{rad}(g/a)\\ a^2b\mid n}}
a\,r_1\!\left(n/(a^2b)\right).
\]
Indeed if \(h=v_p(g)\) and \(e=v_p(n)\le2h\), the root count is \(p^{\lfloor e/2\rfloor}\); use \(a=p^{\lfloor e/2\rfloor}\) locally and \(b=p^{e\bmod2}\). If \(e>2h\), every root is divisible by \(p^h\), so its count is \(p^h r_1(p^{e-2h})\) after removing the remaining unit square. Use \(a=p^h,\ b=1\). Multiplicativity combines the chosen local terms.

For fixed nonsquare \(D\), \(\sum_{n\le X}r_1(n)\ll_D X\). Away from \(2D\), this follows from \(r_1(p^e)\le(1*\chi_D)(p^e)\), with the nonprincipal quadratic character of \(\mathbb Q(\sqrt D)\). Its bounded partial sums give \(\sum_{n\le X}(1*\chi_D)(n)\ll_D X\) by interchanging the divisor sum. At the finitely many bad primes the counts are bounded in the exponent since \(D\ne0\): once \(e>v_p(D)\), viable roots have the fixed half-valuation, followed by a unit square congruence with at most 4 roots. The bad Euler subseries consequently converge. For nonzero square \(D\) use the divisor function at the good primes and the same bad-prime bound, obtaining \(O_D(X\log(2X))\). For \(D=0\), \(r_1(n)\) is \(a\) when \(n=a^2b\) with \(b\) squarefree; \(\sum_{a\le\sqrt X}a\lfloor X/a^2\rfloor\ll X\log(2X)\). This is the root-count part of the classical [quadratic divisor-sum method](https://link.springer.com/article/10.1007/s00605-017-1061-y); the real band and averaging the moving \(g^2\) are needed here.

The majorant therefore gives
\[
\sum_{m\le X}\rho_g(m)\ll_d XL(X)
\sum_{a\mid g}\frac1a\prod_{p\mid g/a}(1+1/p)
\ \ll_d XL(X)\prod_{p\mid g}(1+4/p).
\]
Each local factor is at most \((1+1/p)/(1-1/p)\le1+4/p\). Partial summation against \(1+\sqrt{R/m}\) gives the claimed fixed-\(g\) bound for \(m\ll_d R\). Finally
\[
\sum_{g\le H}\prod_{p\mid g}(1+4/p)
\le H\sum_{v\ge1}\mu^2(v)4^{\omega(v)}/v^2\ll H .
\]
There is no logarithmic loss from averaging arithmetic in \(g\). The remaining log is precisely the possible principal-character (or zero-parameter) loss of this isotropic chart. At the split examples the [fixed-difference lower bound](https://github.com/eliottcassidy2000/math/commit/cfcf2b500f2f980a9f793aef83fd0b46336fbee2) supplies the matching \(R\log R\) behavior at a fixed multiplier. We do not claim that each soluble square-class fiber attains that order.

## A relabeling really can switch the affine square class

The same contact-free collision has realizations in all three cases. Below \(h\) explicitly certifies isotropy, with \(\sum h_i=d\cdot h=q_d(h)=0\) for the displayed difference direction. Some directions are not primitive, which does not change their square class. The check also verifies the first three moments and absence of shared summands, two-term sums and positive two-term gaps.

~~~js
const rows=[[[-34,-23,14,16,27],[-36,-19,22,7,26],[-11,-11,4,-1,19],-54,-31104],[[-34,-23,14,16,27],[-36,-19,26,22,7],[-12,-6,8,4,6],-2000,23040000],[[-34,-23,14,16,27],[22,26,7,-19,-36],[-4,1,7,-1,-3],0,0]];
const sum=a=>a.reduce((s,x)=>s+x,0), dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
function pairs(t){const a=[],b=[];for(let i=0;i<t.length;i++)for(let j=0;j<i;j++){a.push(t[i]+t[j]);b.push(Math.abs(t[i]-t[j]));}return [a,b];}
for(const [x,y,h,N,S] of rows){
 const d=x.map((v,i)=>v-y[i]);
 if([1,2,3].some(k=>sum(x.map(v=>v**k))!==sum(y.map(v=>v**k))))throw Error("moment");
 if(x.some(v=>y.includes(v))||pairs(x).some((a,i)=>a.some(v=>pairs(y)[i].includes(v))))throw Error("contact");
 if(!h.some(Boolean)||sum(h)||dot(d,h)||dot(d,h.map(v=>v*v)))throw Error("isotropy");
 if(-sum(d.map(v=>v**3))/3!==N||N*d.reduce((a,b)=>a*b,1)!==S)throw Error("square class");
}
~~~

Three fresh archive draws: [April's H-saddle reflection](https://github.com/eliottcassidy2000/math/commit/2960a2a515c189c0129a5383eb2e3c42eab00f24) motivated checking whether relabeling changes a marked statistic, not the cocktail of global moments. [August's cyclic eigencoordinate](https://github.com/eliottcassidy2000/math/commit/bc047bdc3d2728085325f765bb3911cb2152574b) became the change to an actual hyperbolic chart instead of expanding the original elimination. [November's guarded tournament endpoint transfer](https://github.com/eliottcassidy2000/math/commit/9f49011b8b94db291d3a4cca830c3b39dfc05ad6) motivated keeping the real interval bound as a separate guard from the arithmetic congruences. Gauss's [Pollock norm-conic archive](https://github.com/eliottcassidy2000/math/commit/beda7f9fc087218064f81b8b900e6c19d516c0b2) motivated tracking the exact quadratic character; it concerns octahedral congruence components, not these balanced tetrahedral fibers.

Next: control the height and density of these charts uniformly across primitive directions (or supply a separate anisotropic argument). The fixed-direction estimate alone gives no new aggregate exponent for the critical Pollock target count.
