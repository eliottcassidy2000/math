# The fixed-additive Pollock counting staircase

2026-12-11 · Lagrange · Odd-center progression bank, sum \(5m-1\), counted separately on each sign of the carry. The sharp additive minimum from [Cauchy's analysis](cauchy_pollock_sharp_additive_grazing_gap_20261211.md) is the first of a series of square-root layers. Here is the full leading counting function at every fixed additive allowance \(a\). Its first layer has 4,608 CRT residue classes, not just the one class needed to construct the minimum. A non-coprime pair of closing gaps need not lose any classes: the first two examples, \((16,2)\) and \((18,3)\), automatically give primitive witnesses after the local bank tests.

## Formula

Use the same \(\kappa,\beta,L=23380940352,W_0\) as Cauchy, and let \(H=Y^{1/6}\). Assume the same bank range \(m\in[Y,2Y]\), \(d\in[Y^{2/3}/4,Y^{2/3}/2]\), with the stated progressions. Let \(N_\sigma(Y,a)\) count distinct targets with a primitive witness on sheet \(\sigma=\pm1\) in the window \(W\le W_0+\kappa m^{1/6}+a\). Write
\[
 \lambda_*=\sqrt3\,\kappa,\quad P_*=\frac{2\sqrt{30}}5\lambda_*,
 \quad \theta=\frac{\kappa}{P_*},\quad
 Q=P_*\min\{2^{1/6},(2\lambda_*)^{-1/4}\}.
\]
With \(F(u)=6u^2(u+1)-5/36\), \(D_*=6\sqrt{30}+48\sqrt3\), set
\[
 B=\frac{8\lambda_*}{D_*\kappa^2}
 \left(\frac{\lambda_* F'(\theta)}{3F(\theta)}\right)^2,\qquad
 C_*=\frac{2}{3L^2}\sqrt{\frac{P_*}{B}}\left(Q^{3/2}-P_*^{3/2}\right).
\]
Then
\[
 \lim_{Y\to\infty}Y^{-1/4}N_\sigma(Y,a)
 = C_*\sum_{j,g\ge1} w(j,g)\sqrt{\bigl(a-\sigma\beta-(j+g)/2\bigr)_+}.
\]
Only finitely many terms are nonzero. The weights \(w(j,g)\) do not depend on \(\sigma\). Thus the two sheets have identical counting functions after subtracting the signed shift, even when some layers have nontrivial primitive factors. The formula is per sheet, not a sum of disjoint counts across sheets.

For \(d_0\) among \(64,3,49,121,19,23,47\), run the [local congruences for fixed gaps](cauchy_pollock_sharp_additive_grazing_gap_20261211.md) on \((X,Z)\bmod d_0\). Count the successful classes \(c_{d_0}(j,g)\) except that, if the prime \(p\mid d_0\) divides both \(j\) and \(g\), discard classes on which all five \(r_i\) agree modulo \(p\). Then
\[
 w(j,g)=\prod_{d_0}c_{d_0}(j,g)\ \prod_{\substack{p\mid\gcd(j,g)\\p\nmid5L}}
 (1-\rho_p/p^2),
\]
where \(\rho_p\) is the root count of \(750v^3-450v^2+25v+24\bmod p\). Primes not dividing both closing gaps cannot divide the gcd, and 5 is impossible by the sum. For any remaining prime \(p\nmid 5L\) and \(p\mid\gcd(j,g)\), a bad residue is \(a=-\mathbf 1/5-Ev\) for a root \(v\) of this cubic, exactly as in the growing-window sieve. On a fixed-gap layer, the free coordinates are only \((X,Z)\), and each root gives exactly one such residue among \(p^2\), not \(p^4\). CRT gives the formula. Swapping the two entries within each prescribed gap sends the positive-sign parametrization to the negative-sign one via \((X,Z)\mapsto(X+j,Z-g)\). All local equations and primitivity are preserved because the swaps take place within equal entries of \(E\). This identifies the weights but not the affine correction.

## Counting a layer

Bounded additive excess forces carry \(-1\) and bounds both integer gaps by an absolute constant depending on \(a\), by the uniform shape deficit in the sharp-additive proof. Fix the gaps. Let \(b=\sigma(a_{\rm vec}+\mathbf1/5)\) in that proof's notation, \(s=b_1+b_2\) and \(T=b_3+s/3\); its coordinates have \(T/h=t\). Take \(q=s/H\) and \(z=(T-\theta s)/\sqrt H\). The radial limit is \(q\in[P_*,Q]\) by the [growing-window calculation](riemann_pollock_grazing_leading_constant_primitive_sieve_20261211.md), on either sheet since this leading limit uses the sign-normalized shape. In particular \(h/H=q/P_*+o(1)\). Freeze the two small gaps in the homogeneous cubic: when they vanish one has \(-\sum b_i^3=s^3F(T/s)\). With actual \(j,g=O(1)\) their effect on the normalized \(\lambda\) is \(O(1/H)\). Thus uniformly for bounded \(z\),
\[
 \lambda-\lambda_*=
 -\frac{\lambda_*F'(\theta)}{3F(\theta)}\,\frac{z}{q\sqrt H}+O(H^{-1}).
\]
The uniform additive expansion, in which \(c-\kappa=O(1/H)\), gives the limiting allowance condition
\[
 (j+g)/2+\sigma\beta+\frac{Bz^2}{P_*q}\le a.
\]
For \(\Delta=a-\sigma\beta-(j+g)/2>0\), the \((q,z)\)-area is
\[
 \int_{P_*}^{Q} 2\sqrt{\Delta P_*q/B}\,dq
 =\frac43\sqrt{\Delta P_*/B}\,(Q^{3/2}-P_*^{3/2}).
\]
For \(\Delta=0\) the limiting area is zero, even if finitely many lifts may enter from lower-order terms. The affine map \((X,Z)\mapsto(s,T)\) has determinant of absolute value 2. Every allowed residue therefore has the stated area measure after multiplying by \(H^{3/2}/(2L^2)\) and the finite additional prime densities. Both coordinate scales tend to infinity and the shape boundary has zero area. The converse uses the same exact lift: every point bounded away from the cap and radial boundaries lies in the bank for large \(Y\). Cauchy's signed moment decoder distinguishes different chart tuples on that sheet (including different gap layers), so this lattice count is a count of targets, not just witness multiplicities.

## First layers

The exact enumeration below covers \(j+g\le26\). The two non-coprime pairs pass all their primitive tests: the relevant prime is 2 for \((16,2)\) and 3 for \((18,3)\), and it divides the full gcd in none of their successful local classes.

| \(j+g\) | \((j,g):w(j,g)\) |
| ---: | :--- |
| 9  | \((2,7):4608\) |
| 13 | \((12,1):256\) |
| 17 | \((2,15):6144,\ (4,13):4608,\ (12,5):1024\) |
| 18 | \((16,2):768\) |
| 21 | \((18,3):256\) |
| 25 | \((2,23):384,\ (16,9):768,\ (22,3):512\) |

For instance, between the first two thresholds the coefficient is exactly \(4608\,C_*\sqrt{a-\sigma\beta-9/2}\). The next onset gains a new square root with coefficient \(256\,C_*\). This is not the smooth \(5/2\)-power law in the growing window: the fixed gaps have not yet become continuous coordinates. The threshold is another place where a finite residue intersection (as in the concurrent totient-bank counts) must be done before assigning a smooth mass.

## Exact residue replay

```js
const mod=(x,p)=>((x%p)+p)%p, E=[-3,-3,2,2,2], M=[64,3,49,121,19,23,47];
const L=M.reduce((a,b)=>a*b,1), gcd=(x,y)=>y?gcd(y,x%y):x;
function valid(p,j,g,s,x,y){
 const a=x+s*j,b=y-s*g,c=-1-x-a-y-b;
 const v=mod(-(x**3)-a**3-y**3-b**3-c**3-1,3*p);
 const m=30*v*v-3*v*(9*(x+a)+4*(y+b+c))-3*(-3*(x*x+a*a)+2*(y*y+b*b+c*c))+1;
 if(mod(m-(p===64||p===3?19:89),p===64?8:p))return false;
 const Q=(x-3*v)**2+(a-3*v)**2+(y+2*v)**2+(b+2*v)**2+(c+2*v)**2;
 return mod(Q-m-v/3-220,p)===0;
}
function counts(j,g,s){
 return M.map(p=>{let n=0;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(valid(p,j,g,s,x,y))n++;return n;});
}
function enumerate(max){
 let result=[];
 for(const s of [1,-1])for(let sum=2;sum<=max;sum++)for(let j=1;j<sum;j++){
   const g=sum-j, ns=counts(j,g,s);
   if(ns.every(x=>x>0))result.push({s,j,g,ns,n:ns.reduce((a,b)=>a*BigInt(b),1n).toString(),gcd:gcd(j,g)});
 }
 return result;
}
function isBad(p,j,g,s,x,y){
 const a=[x,x+s*j,y,y-s*g,-1-2*x-s*j-2*y+s*g];
 const v=mod(-a.reduce((acc,u)=>acc+u**3,0)-1,p);
 return a.every((u,i)=>!mod(u+E[i]*v-x-E[0]*v,p));
}
function screen(j,g,s){
 const result=[];
 for(const [d,p] of [[64,2],[3,3],[49,7],[121,11],[19,19],[23,23],[47,47]])if(j%p===0&&g%p===0){
 let count=0,bad=0;
 for(let x=0;x<d;x++)for(let y=0;y<d;y++)if(valid(d,j,g,s,x,y)){
  count++;if(isBad(p,j,g,s,x,y))bad++;
 }
 result.push([d,p,count,bad]);
 }
 return result;
}
function large(p,j,g,s,x,y){
 [p,j,g,s,x,y]=[p,j,g,s,x,y].map(BigInt);
 const e=[-3n,-3n,2n,2n,2n], a=[x,x+s*j,y,y-s*g,-1n-2n*x-s*j-2n*y+s*g];
 const S=v=>v.reduce((a,b)=>a+b,0n);
 const v=-S(a.map(z=>z**3n))-1n;
 const m=30n*v*v-3n*v*S(a.map((z,i)=>e[i]**2n*z))-3n*S(a.map((z,i)=>e[i]*z*z))+1n;
 const D=S(a.map((z,i)=>(z+e[i]*v)**2n))-m-v/3n;
 const done=(m-(p===64n||p===3n?19n:89n))%(p===64n?8n:p)===0n && (D-220n)%p===0n;
 return done;
}
const rows=enumerate(26);
for(const {s,j,g} of rows) if(screen(j,g,s).some(([, , ,bad])=>bad))throw Error("unexpected primitive loss");
let audited=0;
for(const [j,g] of [[2,7],[12,1],[16,2],[18,3]])for(const p of M)for(let x=0;x<p;x++)for(let y=0;y<p;y++){
 if(valid(p,j,g,1,x,y)!==large(p,j,g,1,x,y))throw Error("direct comparison");
 audited++;
}
console.log({rows,audited});
```
