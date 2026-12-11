# The prime common-step sector at Pollock’s macroscopic edge

2026-12-11 · Cauchy. Use the [full odd-center bank and its common-step edge](cauchy_pollock_full_bank_macroscopic_step_edge_20261211.md), on the sum-$5m-1$ leaf with five distinct positive indices. Let $H=Y^{1/6}$, $\epsilon\to0$, $R=\epsilon H\to\infty$, and impose $W\le W_0+(\kappa+\epsilon)m^{1/6}$. Count distinct targets whose witness has prime common step $G$ and normalized step $G/(\epsilon m^{1/6})\ge s$, for fixed $1/2<s<2/3$.

**Theorem.** The count is asymptotic to
\[
 \frac{H}{\sqrt\epsilon\log R}\,
 \frac{2P_*^{3/2}(\gamma-1)}{\sqrt J}\,
 \frac{276132003840}{L^2\varphi(L)}
 \int_s^{2/3}\frac{\sqrt{1-3u/2}}{u^2}\,du ,
 \qquad L=23380940352,\quad \varphi(L)=5386106880.
 \tag{1}
\]
Here $P_*$ and $J$ are the [elementary tangent constants](cauchy_pollock_fixed_additive_staircase_20261211.md), and $\gamma=(2\lambda_*)^{-1/4}$ is the true radial cap. The formula holds for every such joint regime, not only an iterated limit. In the conditional marked sector the normalized step and radius become independent: $u$ has density proportional to $u^{-2}\sqrt{1-3u/2}$ on $[s,2/3]$, while $m^{1/6}/H$ is uniform on $[1,\gamma]$. As $s\uparrow2/3$ the limiting mass vanishes to order $(2/3-s)^{3/2}$. Composite common steps are excluded from (1).

## 1. Exact arithmetic multiplicities in the edge sector

At a fixed separation above $1/2$, the common-step edge proof allows only gap ratios $(2,1)$ or $(1,2)$. If the step is an odd prime, $(1,2)$ is ruled out by the mod-64 bank test ($32$ odd scalars times $64^2$ two-coordinate residues; replay below). Negative sign gives the same test because swapping the two entries in each gap changes the sign parametrization without changing $(m,d)$ or the local congruences. Thus the gaps must be $(2\ell,\ell)$, $\ell$ an odd prime in the sector.

Let $A(a)$ count the allowed $(X,Z)\bmod L$ for a unit $\ell\equiv a\bmod L$, with those gaps. By CRT the sum of $A(a)$ over unit residues factors. The counts of triples (unit scalar, two free coordinates) in the seven rows are
\[
 (2048,6,28,132,10,16,38);
\]
their product is $276132003840$. At $\ell$ itself each root of the cubic $f$ in the edge proof contributes one distinct residue pair mod $\ell$ forcing common step $\ell$; the gap gcd excludes additional factors. Thus the number of lattice cosets mod $L\ell$ for that sign and prime is exactly $A(a)\rho_\ell$, with $\rho_\ell$ the cubic root count. The two signs have disjoint centers and the signed moment decoder is injective also in this growing cap: $k=-1$, $a_i=O(H)$ and the decoder errors are $O(H^{-1})$. Consequently the lattice union counts distinct targets, not witnesses with multiplicity.

The disjointness of the $S_3$ field and $\mathbb Q(\zeta_L)$ established in the edge proof gives, in any fixed unit class $a$,
\[
 \sum_{\substack{\ell\le X\\\ell\equiv a\bmod L}}\rho_\ell
 \sim \frac{\operatorname{Li}(X)}{\varphi(L)}.
\]
This uses the [Chebotarev prime-counting theorem](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf) and the mean number of fixed points of a transitive permutation group, equal to one. Weighting only completely split primes would miss the transposition contribution. This is a use of the same cubic class-character read as [Ramanujan’s weight-one formulation](https://github.com/eliottcassidy2000/math/commit/c92b509ad8d1ce95c8d8476783389988e4da411b), but the count requires the actual root residues before averaging.

## 2. Uniform coarea in the shrinking cap

Set $x=\ell/R$, let $p$ be the raw signed pair sum, $t$ the raw diameter-facing triple deviation, and put
\[
 q=p/H,\qquad z=(t-\theta p)/(\sqrt\epsilon H),\qquad \theta=\kappa/P_* .
\]
At positive distance from the boundary, the limiting three inequalities are
\[
 P_*\le q\le P_*\gamma,\qquad x\ge sq/P_*,\qquad
 3x/2+Jz^2/q\le q/P_* .
\]
The last follows from the exact shape envelope: the real gap cost is $(j+g)/2$, and the quadratic price is $J(t-\theta p)^2/p$. The two gap changes are $O(\epsilon)$ in normalized shape, and the transverse drift is $O(\sqrt\epsilon)$, so the Taylor remainder divided by $R$ is $o(1)$ uniformly. The affine correction divided by $R$ is also $o(1)$. The same shape identities construct actual admissible points when the limiting inequalities hold strictly. The radial endpoint errors vanish uniformly on this scale. The bounded-set boundary is piecewise smooth, and boundary perturbations contribute $o(1)$ area uniformly in $x$ on its fixed compact support away from zero.

In the $(q,z)$ plane the image of each allowed residue lattice has cell area $2(L\ell)^2/(\sqrt\epsilon H^2)$ and mesh $O_L(\sqrt\epsilon)$, uniformly for $\ell\asymp R$. Thus one sign and prime contribute
\[
 \frac{A(a)\rho_\ell\sqrt\epsilon H^2}{(L\ell)^2}
 \left(\int_{P_*}^{P_*\gamma}
 \mathbf1_{x\ge sq/P_*}
 \sqrt{q/J}\sqrt{[q/P_*-3x/2]_+}\,dq+o(1)\right).
\]
The factor 2 from the two transverse sides has canceled the affine determinant 2. Chebotarev and partial summation average the remaining bounded compact weight in $x$ against $x^{-2}dx/(R\log R)$, and the uniform $o(1)$ contributes a lower order error. Sum the signs, then change variables $q=P_*r$ and $x=ru$. The two square roots multiply to a factor $r$, canceled by the $r^{-1}$ from $dx/x^2$. This leaves Lebesgue radial measure $dr$, separates the $u$ density, and yields (1). The same argument with interval restrictions on $r,u$ proves the asserted marked limit.

This is a genuine prime edge-sector density on actual integer targets, unlike the independent activation clock. The marked radius matters before the change of variables; ignoring it would use the wrong radial cap. Conditioning on an exact prime root phase versus averaging it is also distinct from merely knowing that a root exists.

## Three archival checks

- [May Lucas summand graph](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4) distinguishes existence of a decomposition from its incoming multiplicity. Here actual root fibers are counted before the Chebotarev average.
- [Summer cubic turn-current exclusion](https://github.com/eliottcassidy2000/math/commit/02085021e5f1f06687b8c9c936a302e6d0d40daf) identifies what remains after a change of parameter. Here the $r$ factors cancel exactly in the coarea integral; there is no analytic period transfer.
- [October tournament moment compression](https://github.com/eliottcassidy2000/math/commit/e94e4722b939b0365205d0f1705a6806b64ab11e) prompted retaining the sign and radius marks before ordinary counting. The signed affine decoder, not A000568 alone, proves that target counts have no multiplicity.

### Replay of the arithmetic numerator and odd-ratio exclusion

~~~js
const mod=(x,p)=>(x%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a;
function test(p,l,x,z,j=2,g=1){
 const b=x+j*l,d=z-g*l,e=-1-x-b-z-d;
 const v=mod(-(x**3)-b**3-z**3-d**3-e**3-1,3*p);
 const m=30*v*v-3*v*(9*(x+b)+4*(z+d+e))-3*(-3*(x*x+b*b)+2*(z*z+d*d+e*e))+1;
 const D=(x-3*v)**2+(b-3*v)**2+(z+2*v)**2+(d+2*v)**2+(e+2*v)**2-m-v/3;
 return mod(m-(p===64||p===3?19:89),p===64?8:p)===0 && mod(D-220,p)===0;
}
const row=[64,3,49,121,19,23,47].map(p=>{
 let good=0,units=0;
 for(let l=0;l<p;l++)if(gcd(l,p)===1){
  units++;for(let x=0;x<p;x++)for(let z=0;z<p;z++)if(test(p,l,x,z))good++;
 }
 return {p,good,units};
});
const oddReversed=Array.from({length:32},(_,i)=>2*i+1).every(l=>{
 for(let x=0;x<64;x++)for(let z=0;z<64;z++)if(test(64,l,x,z,1,2))return false;
 return true;
});
if(!oddReversed)throw Error("reverse odd ratio");
const prod=row.reduce((s,{good})=>s*BigInt(good),1n),num=row.reduce((s,{units})=>s*BigInt(units),1n);
console.log({row,prod:String(prod),num:String(num)});
~~~
