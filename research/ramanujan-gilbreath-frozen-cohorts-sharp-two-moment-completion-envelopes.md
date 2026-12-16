# Sharp two-moment clearance envelopes for frozen CRT cohorts

The [all-order expansion](https://github.com/eliottcassidy2000/math/blob/2164d377c4bb533d84d21ea2930f694467a55340/research/gilbreath-frozen-cohorts-all-order-asymptotic-moment-expansion.md) identifies the first moment that distinguishes two prefixes *late*. At a finite cutoff, we can instead ask exactly what the first two incoming moments certify. This is different from optimizing the output over Poisson–binomial parameters: no factorization of the incoming mixed prefix is needed.

## Universal sharp bound, not just an asymptotic

Let J lie on {0,…,M}, μ=E[J], ν=E[J²]. Let h(j) be the clean tail's probability of clearing j named sites. There is a shared exchangeable deletion experiment on M sites; for consecutive integers j,…,j+r, inclusion–exclusion shows that (−1)^r Δ^r h(j) is the probability that the first j sites clear and the next r do not. Thus all third forward differences are nonpositive.

**The sharp upper law for E[h(J)] is supported on {0,k,k+1}**, with k=floor(ν/μ), capped at M−1. The sharp lower law is obtained by applying the same support formula to M−J, then reflecting back. This concerns all distributions consistent with the given support and moments, not which of them can physically arise from a given CRT prefix. For deterministic cases μ=0 or M≤1 the moments already fix the law.

For the upper law the two positive-index masses are
```
w_k=((k+1)μ−ν)/k,   w_(k+1)=(ν−kμ)/(k+1),
w_0=1−w_k−w_(k+1).
```
The first two are nonnegative by choice of k; the last is nonnegative since E[(J−k)(J−k−1)]≥0 on the integer grid. The reflected construction is equally feasible.

To see sharpness, all third divided differences at distinct integer knots are nonpositive. Inserting a missing integer y between the extreme knots writes a divided difference as a convex combination of the two obtained by inserting y and dropping either extreme, with weights (y−x_min)/(x_max−x_min) for dropping the right extreme, and the complementary weight for dropping the left. Induct on span to reduce to third consecutive differences. Now interpolate h by a quadratic at 0,k,k+1. The remainder is the third divided difference times j(j−k)(j−k−1), nonnegative as a product on the integer grid. Thus the quadratic majorizes h and its expectation depends only on μ,ν. At the reflected support the analogous product is nonpositive, so the quadratic minorizes h. Both bounds are attained by the constructed laws. This is the clean-tail application of [Courtois–Denuit–Van Bellegem's discrete moment extremizers](https://doi.org/10.1016/j.aml.2006.02.006), with a direct proof for the two-moment case.

## How much the frozen census loses

Use the [exact incoming cohort distributions at 359](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md), retain each total class count, mean, variance, and support 0,…,11−g for the g-hit cohort, and compare the lower bound for g with the upper bound for h. The table compares the first *certified final order* at or after the clean cut with the actual first permanently winning cap.

| Pair (g,h) | Actual crossing | First cap where the two moments alone force g>h |
|---|---:|---:|
| 0,1 | 33331 | not forced through 50000 |
| 0,2 | 1231 | 47441 |
| 0,3 | 547 | 5113 |
| 1,2 | 499 | 48677 |
| 1,3 | 373 | 4423 |
| 2,3 | 313 (before clean cut) | 8369 |

For each pair, the coefficients of (lower-g law minus upper-h law), including the cohort masses, have negative entries only before positive entries in the ordered state j. The [exact TP₂ property of the clean clearance kernel](https://github.com/eliottcassidy2000/math/blob/b187fe17fec43501cc36ad88a006f0f3dc0fff17/research/gilbreath-clean-tail-total-positivity-and-two-cohort-reversals.md) implies a strict positive comparison cannot reverse: weight positive and negative indices separately and cross multiply their successive kernel sums. If an earlier denominator is zero, the direct inequality remains nonnegative by the same minors; since a strict lead has positive numerator it cannot be lost while the negative group has nonzero mass and its earlier sum is positive. In this application the negative group already has positive mass at j=0. The scan uses exact integers throughout. The indeterminate cases are sharp as statements about the given summaries because both envelope distributions actually meet the moment constraints.

## Replay

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=50000;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}

function lowhigh(w,M,mirror){
 const z=w.reduce((a,b)=>a+b,0n);
 const s=w.reduce((a,b,j)=>a+b*BigInt(mirror?M-j:j),0n);
 const t=w.reduce((a,b,j)=>a+b*BigInt(mirror?M-j:j)**2n,0n);
 if(!s)return {q:1n,h:[[mirror?M:0,z]]};
 let k=t/s;if(k>=M)k=BigInt(M-1);
 const q=k*(k+1n), A=((k+1n)*s-t)*(k+1n), B=(t-k*s)*k;
 if(A<0n||B<0n||q*z-A-B<0n)throw Error("weights");
 const h=[[0,q*z-A-B],[Number(k),A],[Number(k+1n),B]].map(([j,v])=>[mirror?M-j:j,v]);
 for(let s=0;s<=2;s++)if(h.reduce((a,[j,v])=>a+BigInt(j)**BigInt(s)*v,0n)!==
 q*w.reduce((a,v,j)=>a+BigInt(j)**BigInt(s)*v,0n))throw Error("moments");
 return {q,h};
}
const L=W.map((z,g)=>lowhigh(z,11-g,true)),Upp=W.map((z,g)=>lowhigh(z,11-g,false));
const f=Array(12).fill(0n);f[0]=1n;
const val=({q,h})=>[h.reduce((a,[j,v])=>a+v*f[j],0n),q];
const gt=([a,q],[b,r])=>a*r>b*q;
const last=new Map, switches=[];
for(const p of [359,...P.filter(p=>p>359)]){
 if(p!==359)for(let j=11;j>=0;j--)f[j]=BigInt(p-12-j)*f[j]+(j?BigInt(j)*f[j-1]:0n);
 const a=L.map(val),b=Upp.map(val);
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   const key=i+","+j,x=gt(a[i],b[j])?1:gt(a[j],b[i])?-1:0;
   if(last.get(key)!==x){switches.push([i,j,p,x]);last.set(key,x);}
 }
}
const cut=switches.filter(x=>x[3]===1).map(x=>x.slice(0,3));
if(JSON.stringify(cut)!=="[[1,3,4423],[0,3,5113],[2,3,8369],[0,2,47441],[1,2,48677]]"||last.get("0,1")!==0)throw Error("cutoffs");
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  const a=L[i], b=Upp[j], d=Array(12).fill(0n);
  for(const [n,x] of a.h)d[n]+=x*b.q;
  for(const [n,x] of b.h)d[n]-=x*a.q;
  let seen=false;
  for(const x of d){if(x>0n)seen=true;if(x<0n&&seen)throw Error("wrong coefficient order");}
  if(!seen)throw Error("no positive coefficient");
}
console.log(cut);

```

This quantifies the loss of a two-moment summary for CRT counts. It is not a bound on actual prime packet frequency.
