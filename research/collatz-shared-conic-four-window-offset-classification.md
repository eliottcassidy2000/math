# Offset windows force the four shared-conic replacements back to the centers

The [fixed-product obstruction](https://github.com/eliottcassidy2000/math/blob/c0bf0bc86bd7df890fb9840c0091c57b4dd5ad49/research/collatz-quarter-phase-two-row-crop-shared-conic-obstruction.md) persists when the four replacement products range over their **whole quotient windows**, and at **every common seed T≥1**. If the four normalized products are to use one conic of the form `(1+c_i x)^2−αx²−βx`, the offsets must be proportional within each rail. Integrality then forces **z=0 on plus**, and gives just **z=0 or −1/4 on minus**. Both plus center products then fail the published T=1 crop. This excludes an offset-only repair in these four windows and in this shared-conic architecture, not other phase patterns or factorizations.

## Exact phase windows

Write `4P=y(N+z)`, with z=δ/y and N=v(2124v+k), v=6144T+1. Keeping the quotient words of the [two-row replacement](https://github.com/eliottcassidy2000/math/blob/d38e5d87ab78bf31be6e60a1422495bc399c161f/research/collatz-quarter-phase-fourteen-two-row-replacement.md) gives the following complete z intervals in the specified phase charts:
```
        y=6192           y=6016
plus    [−1/12,1/4)     [−11/47,13/47)
minus   [−1/4,1/12)     [−13/47,11/47)
```
The congruence fixes the shifts of the twenty orders. Each floor constraint gives an interval with endpoints affine in N. The displayed active endpoints have slope zero; every other constraint only loosens as N increases from T=1 (checked in the replay). Because y is a multiple of four, integrality of P imposes z∈(4/y)Z. A common z in two windows on the same rail must therefore lie in (1/4)Z, since gcd(6192/4,6016/4)=4. The plus intersection is [−1/12,1/4), so it admits only zero. The minus intersection is [−1/4,1/12), so it admits zero and the included −1/4 endpoint. Thus the surviving pairs of normalized offsets are (0,0) and (0,−1/4); this is the collinearity test only, not a claim that each choice fits the physical crop.

## Why the two offsets have to coincide on each rail

Let ℓ=2124, k_+=2791 and k_−=−895. At the chosen seed v put B=ℓv²+kv+z and A=2ℓv+k. The coefficient-plane point is
```
u=A/B,     4w−u²=(4ℓz−k²)/B²,     w=ℓ/B.
```
On one rail w=(ℓ/A)u. A secant between distinct offsets on that rail has slope `4ℓ/A−u₁−u₂`. For all v≥6145 and |z|≤1, B lies between 0.99ℓv² and 1.01ℓv², and A lies between 1.99ℓv and 2.01ℓv. The same-rail slope is therefore less than −1/v. In contrast the slope between rails is bounded in magnitude by 4/v²: each vertical coordinate is strictly smaller than 2/v⁴ in absolute value, and the two u values differ by more than 1/v². For the latter assertion the numerator of u_+−u_− is `−3686ℓv²+A_+z_−−A_−z_+`, of magnitude greater than 3600ℓv², with denominator below (1.01ℓv²)². Thus no line through two distinct points on one rail can pass through a point of the other. The map z→u on each rail is injective. Collinearity forces equal normalized offsets on each rail.

## Physical test at the seed

The nearest plus factorizations of the zero-offset phase-6192 and phase-6016 products at T=1 are `9883980×12564067` and `9609620×12555464`. They both exceed the crop cap 12,454,183. The exact divisor replay checks no better split. On minus, the surviving z=−1/4 alternative has nearest phase-6016 split 7909846×15249244 and therefore also fails the smaller T=1 minus crop. At later seeds the arithmetic conclusion is only about which offsets can share the conic; physical factor balance requires its own check.

```js
const L=2124n,V=6145n,coeff=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(a,b)=>(a%b+b)%b;
const rows=[
 [2791n,297n,6192n,860n,-1n,12n,1n,4n],
 [2791n,297n,6016n,1616n,-11n,47n,13n,47n],
 [-895n,1227n,6192n,-600n,-1n,4n,1n,12n],
 [-895n,1227n,6016n,-1120n,-13n,47n,11n,47n]
];
for(const [k,r,y,delta,l,ld,h,hd] of rows){
 const N=V*(L*V+k);
 let lower=false,upper=false;
 for(let i=0;i<20;i++){
  const c=coeff[i%10],a=(i>=10?48n:0n)-mod(c*(k+L)-4n*r,6144n),q=(y*N+delta)/(c*N+a);
  const lo=q*(c*N+a)-y*N,hi=(q+1n)*(c*N+a)-y*N;
  if(q*c>y||(q+1n)*c<y||lo*ld>l*y||hi*hd<h*y)throw Error('wrong wall or slope');
  lower||=q*c===y&&lo*ld===l*y;
  upper||=(q+1n)*c===y&&hi*hd===h*y;
 }
 if(!lower||!upper)throw Error('active constraints');
}
if(gcd(6192n/4n,6016n/4n)!==4n)throw Error('offset grid');
for(const [y,a,b] of [[6192,9883980,12564067],[6016,9609620,12555464]]){
 const P=y/4*Number(V*(L*V+2791n));
 if(a*b!==P||a>b)throw Error('center factor');
 for(let x=a+1;x*x<=P;x++)if(P%x===0)throw Error('better split');
}
const m=376*(4*Number(V*(L*V-895n))-1), aa=7909846, bb=15249244;
if(aa*bb!==m)throw Error('minus boundary factor');
for(let x=aa+1;x*x<=m;x++)if(m%x===0)throw Error('better minus boundary split');

```
