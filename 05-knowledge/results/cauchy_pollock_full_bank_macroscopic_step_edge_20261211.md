# The full Pollock progression bank has a much larger sharp gcd edge

2026-12-11 · Cauchy. In the [odd-center progression bank](cauchy_pollock_sharp_additive_grazing_gap_20261211.md), allow **all** distinct positive witnesses on the sum-$5m-1$ leaf, not just one four-coordinate CRT coset. Put $H=Y^{1/6}$ and take any regime $\epsilon\downarrow0$, $\epsilon H\to\infty$ with $W\le W_0+(\kappa+\epsilon)m^{1/6}$. Write $G=\gcd(n_2-n_1,\ldots,n_5-n_1)$ after sorting, and $\gamma=(2\lambda_*)^{-1/4}$, $\lambda_*=\sqrt3\kappa$.

**Theorem.** The sharp full-bank limits are
\[
 \sup \frac{G}{\epsilon m^{1/6}}\ \longrightarrow\ \frac23,\qquad
 \sup \frac{G}{\epsilon H}\ \longrightarrow\ \frac{2\gamma}{3}.
\]
Both are attained asymptotically by prime common steps in every sufficiently large window. For any fixed $\eta>0$, above normalized step $1/2+\eta$ in the first normalization the two short gaps divided by $G$ must be $(2,1)$ or $(1,2)$. This is an edge theorem about the bank on a specified sum leaf, not a macroscopic distribution or a proof of Pollock.

## 1. Equal gaps fail modulo 8, without primitivity

The sharp shape envelope implies carry $k=-1$ and the two positive short integer gaps $j,g$ satisfy $j+g\le(2+o(1))\epsilon m^{1/6}$, since each has half-unit leading cost and the transverse penalty is nonnegative. This uses $\epsilon H\to\infty$ so the bounded affine correction is negligible.

Write $X=a_1,Z=a_3$ in the signed gap chart of the additive proof. If $j=g$, the bank conditions $m\equiv19\bmod8$, $2d\equiv220\bmod8$ have no solution. Exactly 512 choices of $(X,Z,j)\bmod8$ certify the claim (the signed change is absorbed by $j\bmod8$). The formulas depend only on those residues: $v\in3\mathbb Z$ and 3 is invertible mod 8. No restriction on $G$ is assumed in this exclusion. Since $G\mid j,g$, the inequality $j\ne g$ implies $j+g\ge3G$. Above $1/2+\eta$ the sum of the two normalized positive gaps is less than 4, forcing one of the two possibilities stated. Also $m^{1/6}\le(\gamma+o(1))H$ because $d/m^{2/3}\to\lambda_*$ and $d\le Y^{2/3}/2$.

## 2. A whole-bank phase with gaps $(2\ell,\ell)$

For positive carry impose the actual gaps $(2\ell,\ell)$. A compatible unit class, with two remaining affine lattice coordinates, is:

| Bank modulus | $\ell$ | $X$ | $Z$ |
| ---: | ---: | ---: | ---: |
| 64 | 1 | 0 | 13 |
| 3 | 1 | 1 | 2 |
| 49 | 1 | 9 | 33 |
| 121 | 1 | 2 | 113 |
| 19 | 2 | 7 | 9 |
| 23 | 1 | 11 | 4 |
| 47 | 2 | 44 | 44 |

In particular $\ell\equiv18720461761\bmod L$, $L=23380940352$. If a prime $\ell\nmid5L$ in that class has a root $v_\ell$ of $750v^3-450v^2+25v+24$, set $a_i\equiv-1/5-E_i v_\ell\bmod\ell$. This is consistent with the two gaps divisible by $\ell$. The congruence $v_\ell=-1-\sum a_i^3$ is exactly the cubic condition, so all indices agree modulo $\ell$. Their gcd is exactly $\ell$ because the two gaps already have gcd $\ell$.

For completeness, the cubic is irreducible by reduction modulo 37 and its discriminant has square class $-57045$. Its $S_3$ splitting field is disjoint from $\mathbb Q(\zeta_L)$: a nontrivial abelian intersection would contain the quadratic discriminant field, which ramifies at 3803, outside $L$. Thus a completely splitting Frobenius and the specified unit class occur simultaneously with positive prime density by the [unconditional Chebotarev theorem of Thorner and Zaman](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf). The fixed field prime-counting asymptotic suffices to choose such primes in any fixed relative interval at large scale.

Fix a radial $\rho\in(1,\gamma)$ and a small fixed $\eta>0$. Choose $\ell$ in the relative interval from $(1-2\eta)2\rho\epsilon H/3$ to $(1-\eta)2\rho\epsilon H/3$. CRT with the two residues modulo $\ell$ lets $X,Z$ track the extremal ray of radius $\rho H$ with errors $O(L\ell)=O(\epsilon H)$. The exact carry lift now has $m^{1/6}=\rho H+O(\epsilon H+1)$ and $\lambda=\lambda_*+O(\epsilon)$, so it lies in both bank size windows. The quadratic shape penalty is $O(\epsilon^2)$; the rounding contributes $O(H^{-1})$ in normalized diameter. The fixed positive margin in the $\ell$ interval absorbs both. The two groups give five distinct positive indices. Taking the scale large, then $\eta$ small and $\rho$ up to $\gamma$, yields both limits.

In [Nemenyi’s fixed-coset theorem](https://github.com/eliottcassidy2000/math/commit/08e5ed74f4c37bcdc297e0ef91065923727a9b5f), the first denominator $481789$ applies to that individual coset, not the whole bank. Its normalized-by-$m^{1/6}$ statement is compatible with the much larger full-bank edge. If the same upper bound $d\le Y^{2/3}/2$ is retained, the conversion from $m^{1/6}$ to $H$ in that theorem should also use $\gamma$, not $2^{1/6}$: $\lambda_*2^{2/3}>1/2$. Its attainability proof can take $\rho$ to $\gamma$ from below.

## Dictionary and archival draws

The two gap arcs on a transitive, pair/triple-marked tournament have the same leading weight. Passing to one CRT coset changes their allowable common ratios; taking the A000568 quotient erases both arcs altogether. The exact obstruction is the missing diagonal modulo 8, not a continuous penalty. It survives across all cosets and both signs.

- [May two staircase models](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94) distinguishes one chart with fixed arc data from the whole object. Here varying the four CRT coordinates changes the sharp edge by orders of magnitude.
- [Summer piecewise cubic wall](https://github.com/eliottcassidy2000/math/commit/7c1822d473805fce53ebd0643184571e7dddbaf3) prompted checking whether a wall-degenerate candidate is retained. Here the continuous optimal gap diagonal is deleted exactly by three bits.
- [October generalized modular cancellation](https://github.com/eliottcassidy2000/math/commit/a057490f986c60add2268d423a7f9ed0f4a8d9b0) prompted exposing the dyadic check separately and lifting the rest by exact CRT, rather than approximating the prime phases.

The joint marked-root tail, two-harmonic orientation test, and finite critical-layer counts in the current thread are distinct from this extreme-support result: averages or marginal root counts alone cannot test whether the equal-gap fiber exists.

## Exact replay

~~~js
const mod=(x,p)=>(x%p+p)%p,E=[-3n,-3n,2n,2n,2n],S=a=>a.reduce((x,y)=>x+y,0n);
function make(x,y,j,g,s){
 const a=[x,x+s*j,y,y-s*g,-1n-2n*x-s*j-2n*y+s*g];
 const v=-S(a.map(z=>z**3n))-1n,r=a.map((z,i)=>z+E[i]*v);
 const m=30n*v*v-3n*v*S(a.map((z,i)=>E[i]**2n*z))-3n*S(a.map((z,i)=>E[i]*z*z))+1n;
 const D=S(r.map(z=>z*z))-m-v/3n;
 return {v,m,D,r};
}
const ok=(v,s)=>{if(!v)throw Error(s)},rows=[[64,1,0,13],[3,1,1,2],[49,1,9,33],[121,1,2,113],[19,2,7,9],[23,1,11,4],[47,2,44,44]];
let cells=0;
for(let j=0n;j<8n;j++)for(let x=0n;x<8n;x++)for(let z=0n;z<8n;z++){
 const {m,D}=make(x,z,j,j,1n);
 ok(mod(m-19n,8n)!==0n||mod(D-220n,8n)!==0n,"diagonal forbidden");
 cells++;
}
function crt(j){let x=0n,L=1n;for(const row of rows){const p=BigInt(row[0]),a=BigInt(row[j]);while(mod(x,p)!==a)x+=L;L*=p;}return x;}
for(const row of rows){
 const [p,l,x,z]=row.map(BigInt),{m,D}=make(x,z,2n*l,l,1n);
 ok(mod(D-220n,p)===0n && mod(m-(p===64n||p===3n?19n:89n),p===64n?8n:p)===0n,"CRT row");
}
const l=crt(1),x=crt(2),z=crt(3),{m,D}=make(x,z,2n*l,l,1n), K=49n*121n*19n*23n*47n;
ok(l===18720461761n&&x===5057689408n&&z===6393500237n,"CRT");
ok(mod(m-19n,24n)===0n&&mod(m-89n,K)===0n&&mod(D-220n,192n*K)===0n,"full bank");
console.log({cells, CRT:[l,x,z].map(String)});
~~~
