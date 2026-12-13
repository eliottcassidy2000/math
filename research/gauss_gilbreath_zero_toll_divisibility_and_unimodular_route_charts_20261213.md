# The divisor carried by a Gilbreath staircase route

[Euclid's geometric budget](https://github.com/eliottcassidy2000/abstract-structures/commit/e582124d6ac7c9e87ca42115dad1518b8c6f5d91) says a very late prime wedge violation must contain a long run of literal zero sibling tolls. The [rooted colour carrier](https://github.com/eliottcassidy2000/math/commit/31f2a248cbace0b6210b8663a732d2e005b5090e) suggested keeping valuation and odd residue separate. There is an exact route invariant joining the two: a route preserves the whole gcd of its input interval, **even if it is not the actual larger-parent route**.

## Unimodular charts

Let x([i,j]) denote the absolute-difference apex on a fixed starting row. Start a route with singleton height h and add one endpoint per step. Each time, the two parent intervals are the old interval on the route and a sister interval with apex s_k. The sister sees the new endpoint and no other unexposed input. Then
```
gcd(all starting heights in the final interval) = gcd(h,s_1,...,s_r).
```
The same holds on a subcone starting at any depth, with gcd of an all-zero list set to zero.

On a fixed assignment of comparison signs throughout the sister cones, each s_k is an integral linear form of earlier inputs and the one new endpoint. That endpoint has just one path to the apex, staying at the extreme end, so its coefficient is ±1. Thus the map to (h,s_1,...,s_r) in exposure order is lower triangular with diagonal ±1. It is an integer unimodular chart (ties can use either valid sign). This proves equality of the ideals and invertibility modulo every odd wheel or power of two with those signs retained. Transitions between two route charts on their common signed domain are integral invertible, not independent parent relaxations. Equivalently, if d divides the already exposed inputs, the sister apex is congruent to ± the new endpoint modulo d, so either produces the same new gcd.

## Consequences for the two staircase directions

* If an actual larger-parent run preserves height h>=2 for r steps, its r+1-cell base in the row where the run began consists entirely of multiples of h and has gcd exactly h, since it includes the original h. The base need not be all zeros and h without a cap.
* If that starting row is capped below 2h, the base must be in {0,h}. Conversely an apex h on this two-valued base is exactly a nonzero scaled Lucas read, and its actual larger-parent route pays zero throughout.
* Every nonzero toll matters for the gcd, even if it vanishes on a chosen odd wheel. Conversely the gcd can be read from only the starting height and nonzero tolls; their locations can be stored separately.
* At positive start depth s, an h-multiple block forces a block one cell longer in row s−1 that is **constant modulo h**, since each adjacent absolute difference is divisible by h. One more row back, if available, the consecutive signed increments are among ±c for that constant c. This does not claim the top prime gaps are all multiples of h for a deep run.
* A run starting in the raw half-gap row does force its consecutive prime endpoints to agree modulo 2h, with one exact gap 2h. Mere long prime colour runs do not rule that out.

If an orange path rooted at index j crosses i>=3t, then t>j/4 since steps consume at most four geometric units each. Its positive tolls number at most H−2 for root height H. So one zero run has length at least (t−H+2)/(H−1). Using [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532), H=O((j log j)^0.525). Therefore a sufficiently late violation requires a divisible block of length at least order j^0.475/(log j)^0.525 at some genuine intermediate cut, with **exact gcd h>=2 and a cell of height h**. This turns the comparison problem into a growing arithmetic window obstruction, but does not exclude such windows.

In the first 8,192 genuine half-gaps, the longest all-zero sibling suffix of any orange route lasts 15, at (i,t)=(2272,22), height 2. Its entire base in row 7 is (2, thirteen zeros, 2,2), with gcd 2. This is a witness, not a global bound.

## Exact replay
```js
function ck(ok,m){if(!ok)throw Error(m)}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function rows(a){const R=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));R.push(a)}return R}
let words=0;
for(let r=1;r<=7;r++)for(let seed=0;seed<96;seed++){
 const a=Array.from({length:r+1},(_,i)=>(seed*seed+17*seed*i+31*i*i+i)%37), R=rows(a), G=a.reduce(gcd,0);
 for(let m=0;m<(1<<r);m++){
  let i=0,h=0;
  for(let t=r;t>0;t--){const d=(m>>(t-1))&1;h=gcd(h,R[t-1][i+1-d]);i+=d;}
  ck(gcd(h,a[i])===G,"gcd chart");words++;
 }
}
const p=[], sieve=new Uint8Array(200000);
for(let j=2;j<sieve.length;j++)if(!sieve[j]){
 p.push(j);if(p.length===8194)break;for(let k=j*j;k<sieve.length;k+=j)sieve[k]=1;
}
const a=Array.from({length:8192},(_,i)=>(p[i+2]-p[i+1])/2), A=[a];
let d=a.map(()=>0), best=[0];
for(let t=1;;t++){
 const v=A.at(-1),u=v.slice(1).map((w,i)=>Math.abs(w-v[i]));A.push(u);
 d=u.map((h,i)=>h>=2&&Math.min(v[i],v[i+1])===0?1+d[i+ +(v[i+1]>v[i])]:0);
 for(let i=0;i<d.length;i++)if(d[i]>best[0])best=[d[i],t,i,u[i]];
 if(!u.some(x=>x>=2))break;
}
ck(String(best)==="15,22,2272,2","longest run");
const [r,t,i,h]=best;const B=A[t-r].slice(i,i+r+1);
ck(B.reduce(gcd,0)===h,"flat block");
console.log({words,best,base:B});
```
