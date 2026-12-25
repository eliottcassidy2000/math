# Consecutive-tail doubling packet off the owner multiple

Extends [the phase-locked family](https://github.com/eliottcassidy2000/each-problem/commit/7fbad7ab5c7851fc7453c4268c37df723296e9ef) to the two-dimensional chart with a nonzero owner residual. For E_g={0,g−4,...,g}, owner t=kg+r, k≥2 and r any fixed integer, take t>g. The following keeps the common phase, not a product of independent marginal distributions.

## Results

The exact limiting model is
    L_r(k) = ∫_[0,1]² f(x,y;floor(14 {k y+r x})) dx dy,
with f the source's signed doubling packet, using slow sectors floor(7(y−ix)) mod7 for i=0..4 and stationary sector0.

For **all integers k≥2 and r**, not just bounded r,
    |L_r(k)| < 1/40.
For the actual packet,
    |Δ(2(kg+r))−L_r(k)| ≤ [4301/294 + 7|r|]/g.
In particular for each fixed r the actual bound |Δ|<1/25 holds uniformly in k≥2 once g> (4301/294+7|r|)/(3/200). For r=±1 this gives g≥1442. Smaller g at nonzero r are not all closed here; for r=0 the preceding all-height theorem is much sharper.

## Common-phase transport and finite error

With x=(j+y)/g, {t x}={ky+rx}. Hence the physical integral is exactly the shifted equally spaced grid average of f(x,y;floor(14{ky+rx})) at each y. Its error is at most the circular x-variation divided by 2g.

Slow walls in x are x=(y−j/7)/i, i=1..4. Between y cuts at multiples of 1/42 their order is fixed. At each slow wall take the maximum, over the fourteen common owner subsectors q, of the absolute jump of f. The sum integrated over y, divided by two, is exactly 8602/(42·14)=4301/294; the integer grid replay below certifies this. The owner q itself has 14|r| cyclic jumps in x, each changing f by at most one. This contributes at most 7|r| to half-variation. Simultaneous walls are safely bounded by the triangle inequality. Thus the exact grid-to-torus error follows.

## Uniform limit bound, including unbounded residuals

For each fixed slow missing mask M⊂{1,...,6}, let f_M(q)=H_M(q)/7 with H_M valued in {-1,0,6}. Put μ_M=(sum_q H_M(q))/98. Define P_M to be the periodic zero-mean primitive of f_M(floor(14u))−μ_M. It is piecewise linear with walls at q/14; differences of primitives thus attain their sup norm at those walls.

At fixed x integrate in y on each constant slow-mask interval, with owner phase ky+rx. Integration of the mean-zero part gives the boundary primitive divided by k. Adjacent intervals cancel at a boundary up to P_(Mleft)−P_(Mright). Since k integer, the two endpoints are also one cyclic boundary. The same argument in x with |r| when r≠0 gives a second bound. Exact integrated cyclic wall variation of primitives is
    C_y=1090180/(84·19208)≈0.6756733306,
    C_x=1090180/(42·19208)≈1.3513466611.
The common mean C=421/57624≈0.0073059836 is independent of k,r. Consequently
    |L_r(k)−C| ≤ min(C_y/k, C_x/|r|)  (ignore the second at r=0).
These are common-phase estimates, not separate averaging of the owner sectors. They imply |L|<1/40 whenever k≥39 or |r|≥77. Only 37·153=5661 pairs remain.

The following exact rational calculation bounds every remaining pair within 1/40. Its interval for the smallest observed limit (k=4,r=−4) has lower endpoint −0.001772808681, and the largest (k=5,r=−10) upper endpoint 0.023474248030. These are finite-box extrema bounds, not global extremality assertions. The largest certified interval width is 2563·10^−12.

## Exact integration formula and replay

Triangulate each slow-mask trapezoid in the y-strips of mesh 1/42. All triangle vertices have coordinates on denominator D=504. For a triangle of area A, set u_i=ky_i+rx_i. If G''(u)=f_M(floor14{u}), then
    ∫_triangle f_M(floor14{ky+rx}) = 2A G[u_0,u_1,u_2],
where the bracket is the second divided difference, with Hermite derivative at coincident arguments. This follows by affine mapping to a standard simplex and two integrations, or the elementary triangular density of a linear coordinate on a triangle. Choose G(u)=μ_M u²/2 + R_M(u) plus an arbitrary linear term, with R_M periodic and R'_M=P_M. The formula reduces to A μ_M+2A R_M[u_0,u_1,u_2]. The linear part cancels.

The replay below does not use an uncontrolled floating tolerance. All triangle vertices, primitive values and divided differences are exact integers/rationals. Each triangle's mean-zero contribution is rounded down at 10^−12 with a corresponding +1 upper error; summing the number of active triangles gives a certified interval. All integer grid coordinates are small and exactly represented.

```js
function exactchart(){const D=504,scale=1000000000000n,Rscale=392n*1372n*BigInt(D)**2n;
function floorDiv(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
let H=Array.from({length:128},(_,mask)=>Array.from({length:14},(_,q)=>{let m=mask&~(1<<(q>>1));return m&&!(m&(m-1))?(m&(1<<(q%7))?6:-1):0}));
let P=H.map(f=>{let sum=f.reduce((a,b)=>a+b,0),p=[0];for(let x of f)p.push(p.at(-1)+14*x-sum);let ps=p.slice(0,14).reduce((a,b)=>a+b,0);return {sum,p,ps,cen:p.slice(0,14).map(x=>14*x-ps)}});
let R=P.map(({p,ps})=>{let full=[0];for(let i=0;i<14;i++)full.push(full.at(-1)+14*(p[i]+p[i+1])-2*ps);return Array.from({length:D},(_,s)=>{let j=Math.floor(14*s/D),u=14*s-j*D;let rn=full[j]*D*D+(28*p[j]-2*ps)*u*D+14*(p[j+1]-p[j])*u*u;let pn=(14*p[j]-ps)*D+14*(p[j+1]-p[j])*u;return [BigInt(rn),BigInt(28*pn)]})});
let tris=[],totalmean=0n,area2total=0,active=0;
function tri(v,mask){let a2=Math.abs((v[1][0]-v[0][0])*(v[2][1]-v[0][1])-(v[1][1]-v[0][1])*(v[2][0]-v[0][0]));if(!a2)return;area2total+=a2;totalmean+=BigInt(a2*P[mask].sum);if(H[mask].some(Boolean)){tris.push({v,a2:BigInt(a2),mask});active++}}
for(let i=0;i<42;i++){let lo=i*12,hi=(i+1)*12,ym=lo+hi,lines=[[0,0],[D,D]];for(let a=1;a<=4;a++)for(let j=-28;j<=7;j++){let x0=(lo-72*j)/a,x1=(hi-72*j)/a;if((x0+x1)>0&&(x0+x1)<2*D){if(!Number.isInteger(x0)||!Number.isInteger(x1))throw Error("vertex off grid");lines.push([x0,x1]);}}
lines.sort((a,b)=>a[0]+a[1]-b[0]-b[1]);for(let j=0;j+1<lines.length;j++){let [a,c]=lines[j],[b,d]=lines[j+1],xm=a+b+c+d;let S=0;for(let l=0;l<=4;l++){let v=Math.floor(7*(2*ym-l*xm)/(4*D));S|=1<<((v%7+7)%7)}let mask=126&~S;tri([[a,lo],[b,lo],[d,hi]],mask);tri([[a,lo],[d,hi],[c,hi]],mask)}}
if(area2total!==2*D*D)throw Error("area");let meanDen=BigInt(2*D*D*98),meanFloor=floorDiv(totalmean*scale,meanDen);
function lim(k,r){let sum=meanFloor;for(let {v,a2,mask} of tris){let z=v.map(([x,y])=>k*y+r*x).sort((a,b)=>a-b),[a,b,c]=z;if(a===c)throw Error("all tie");let [Ra,Pa]=R[mask][((a%D)+D)%D],[Rb,Pb]=R[mask][((b%D)+D)%D],[Rc,Pc]=R[mask][((c%D)+D)%D];let N1=b===a?Pa:Rb-Ra,D1=BigInt(b===a?1:b-a),N2=c===b?Pb:Rc-Rb,D2=BigInt(c===b?1:c-b);
sum+=floorDiv((N2*D1-N1*D2)*a2*scale, D1*D2*BigInt(c-a)*Rscale)}
return [sum,sum+BigInt(tris.length+1)]}
let mn=[1000000000000n],mx=[-1000000000000n],checks=0;
for(let k=2;k<=38;k++)for(let r=-76;r<=76;r++){let [l,u]=lim(k,r);if(l<mn[0])mn=[l,k,r];if(u>mx[0])mx=[u,k,r];if(l< -25000000000n||u>25000000000n)throw Error("limit fail "+[k,r,l,u]);checks++}
return {active,checks,mean:[String(totalmean),String(meanDen)],mn:mn.map(String),mx:mx.map(String),error:tris.length+1}}

console.log(exactchart());
```

Separate integer variation receipt (sign scores H are scaled by seven):
```js
function wallReceipt(){
 const H=Array.from({length:128},(_,mask)=>Array.from({length:14},(_,q)=>{let m=mask&~(1<<(q>>1));return m&&!(m&(m-1))?(m&(1<<(q%7))?6:-1):0}));
 const P=H.map(f=>{let S=f.reduce((a,b)=>a+b,0),p=[0];for(let h of f)p.push(p.at(-1)+14*h-S);let sum=p.slice(0,14).reduce((a,b)=>a+b,0);return p.slice(0,14).map(v=>14*v-sum)});
 let c=(a,b)=>Math.max(...P[a].map((x,j)=>Math.abs(x-P[b][j]))),d=(a,b)=>Math.max(...H[a].map((x,j)=>Math.abs(x-H[b][j]))),Y=0,X=0,slow=0;
 for(let a=0;a<84;a++){let x=2*a+1,ys=new Set([0,168]);for(let i=0;i<=4;i++)for(let j=-28;j<=7;j++){let y=i*x+24*j;if(y>0&&y<168)ys.add(y)}let y=[...ys].sort((a,b)=>a-b),m=[];for(let j=0;j+1<y.length;j++){let ym=y[j]+y[j+1],s=0;for(let i=0;i<=4;i++){let v=Math.floor(7*(ym-2*i*x)/336);s|=1<<((v%7+7)%7)}m.push(126&~s)}for(let j=0;j<m.length;j++)Y+=c(m[j],m[(j+1)%m.length])}
 for(let a=0;a<42;a++){let y=2*a+1,xs=new Set([0,1008]);for(let i=1;i<=4;i++)for(let j=-28;j<=7;j++){let x=(y-12*j)*(12/i);if(x>0&&x<1008)xs.add(x)}let x=[...xs].sort((a,b)=>a-b),m=[];for(let j=0;j+1<x.length;j++){let xm=x[j]+x[j+1],s=0;for(let i=0;i<=4;i++){let v=Math.floor(7*(24*y-i*xm)/2016);s|=1<<((v%7+7)%7)}m.push(126&~s)}for(let j=0;j<m.length;j++){X+=c(m[j],m[(j+1)%m.length]);slow+=d(m[j],m[(j+1)%m.length])}}
 if(Y!==1090180||X!==1090180||slow!==8602)throw Error("wall mismatch");return {Y,X,slow};
}
console.log(wallReceipt());
```
The breakpoints for vertical wall ordering lie on 1/84 (solve (i−j)x=(a−b)/7), those for horizontal wall ordering on 1/42 (same chart as the source). Thus midpoint enumeration on these meshes is **exact** for the integrated variation, not an approximation.

Archive comparisons: [torus-band polygons](https://github.com/eliottcassidy2000/math/blob/50d80454cb2d7c76a74b7704d7f637ad17942af2/01-canon/theorems/THM-599-torus-band-theorem.md), [Nemenyi rational variation](https://github.com/eliottcassidy2000/math/blob/50d80454cb2d7c76a74b7704d7f637ad17942af2/research/nemenyi-andrica-three-box-rational-variation-certificate.md), [birthday Fourier phase](https://github.com/eliottcassidy2000/math/commit/ab9b061e903d847a24d3eb38e3284c4d12dc4585). The common structure is a signed periodic wall primitive and a literal coupled phase. No claim of the unrestricted LRC, arbitrary cores, or complete finite-height closure for nonzero residuals.
