# Four fixed witnesses already obstruct integer placement of the original Gilbreath crown

The [nine literal prime blocks in phase 271](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md) fix one witnessed root per cell. The last root was independently trial-divided at every one of its eleven retained offsets, through all 4,192,923 primes up to 71,353,570. The phase and omitted wheel-site divisors were also checked.

Euler [excluded all five-pin spanning trees](https://github.com/eliottcassidy2000/math/blob/1063ea80911da7923abaccd6f16121ce503e4821/research/euler-gilbreath-original-nine-five-anchor-integral-obstruction.md). Here **no four of those nine roots** can be used in a positive additive placement of the same nine prime tapes, with every root still in phase 271 modulo 2310. The result uses only primality at required sites, not the additional compositeness checks. It does not rule out alternate roots or three pins.

## Exact reduction and census

Regard a cell as an edge of the row/column bipartite graph. There are 126 four-edge sets. Nine are rectangles, and all nine have nonzero alternating sum of the pinned roots. The other 117 are forests with two connected components, counting isolated vertices. Propagate row and column potentials along the four edges, using one arbitrary gauge per component. Keep the first component fixed. Adding h to the second component's rows and subtracting h from its columns preserves all four pins. Thus every chart is A_e+B_e h, with B_e in {-1,0,1}; the allowed wheel phase makes this h run in a single class modulo 2310. Use t with step 2310 in that class.

Intersect the nine inequalities A_e+2310 B_e t >= 271 in the shifted gauge. This is exact positivity since the smallest positive root in the fixed phase is 271. It rejects 48 forests. The first universally obstructing prime rejects 54 more forests at 13, 6 at 17, 5 at 19 and 1 at 31. To obtain each obstruction, remove every t residue with some required site zero modulo that prime. A required site is at least 271, so none can equal its rejecting prime.

The three survivors have finite intervals and are replayed below. Masks encode the four pins using row-major edge indices 0 through 8. CRT uses primes 13 through 37, modulus 3,212,440,751, then intersects each residue class with the exact positive interval.

| Mask | CRT classes | Positive parameters through 37 | Through 59 | Through 71 |
| ---: | ---: | ---: | ---: | ---: |
| 113 | 112 | 27 | 0 | 0 |
| 291 | 90 | 1548 | 3 | 0 |
| 338 | 45 | 1 | 0 | 0 |

The last three parameters, all for mask 291, are -44,548,040,277 (67 divides site 40 in cell 2), -3,097,145,688 (61 divides site 18 in cell 4), and -47,744,982,519 (71 divides site 6 in cell 2 and site 0 in cell 3). Thus 71 is sharp for this consecutive small-prime cutoff: the last of these survives all primes through 67.

This is the distinction between a residue tensor with nonempty local fibers and an integer tensor that has to land within a fixed height window. The two components supply one relative translation, but the two signs on crossing edges can bound it on both sides. The natural next test is three pins (two relative translations), or replacing some of the named witnesses before pinning. Neither this obstruction nor the completed independent realization settles general prime adjacency or Gilbreath.

## Replay (JavaScript, exact integers within the safe range)

```js
const X=[127405557782851,308138266721941,3116248935301,48770735955751,224845326361,342251757811,1192487514181,5091332003248531,2420506051];
const T=["3263453436","3263615436","3263633436","3245453436","3245615436","3245633436","3623453436","3623615436","3623633436"];

const W=T.map(w=>{let x=0;return [0,...Array.from(w,d=>x+=2*+d)]});
const mod=(a,p)=>(a%p+p)%p, id=Array.from({length:9},(_,i)=>i);
const primes=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const killed={}, remaining=[], exceptional=[];
for(let mask=0;mask<512;mask++){
 const I=id.filter(i=>mask>>i&1);
 if(I.length!==4)continue;
 const v=Array(6).fill(null),g=Array(6).fill(-1);
 let c=-1;
 for(let j=0;j<6;j++)if(v[j]===null){
  v[j]=0;g[j]=++c;
  for(let z=0;z<6;z++)for(const i of I){
   let a=i/3|0,b=3+i%3;
   if(g[a]===c&&v[b]===null){v[b]=X[i]-v[a];g[b]=c;}
   if(g[b]===c&&v[a]===null){v[a]=X[i]-v[b];g[a]=c;}
  }
 }
 if(c!==1){
  if(!I.some(i=>v[i/3|0]+v[3+i%3]!==X[i]))throw Error('consistent cycle');
  killed.cycle=(killed.cycle??0)+1;continue;
 }
 let A=id.map(i=>v[i/3|0]+v[3+i%3]);
 const B=id.map(i=> +(g[i/3|0]===1)- +(g[3+i%3]===1));
 const k=B.findIndex(d=>d!==0), phase=mod((271-A[k])*B[k],2310);
 A=A.map((a,i)=>a+B[i]*phase);
 if(A.some(a=>mod(a,2310)!==271))throw Error('phase');
 let L=-Infinity,U=Infinity,bad=false;
 for(const i of id){
  if(B[i]>0)L=Math.max(L,Math.ceil((271-A[i])/2310));
  else if(B[i]<0)U=Math.min(U,Math.floor((A[i]-271)/2310));
  else if(A[i]<271)bad=true;
 }
 let key=bad||L>U?'negative':null, good=[];
 const hits=(p,t)=>id.flatMap(i=>W[i]
    .filter(o=>mod(mod(A[i]+o,p)+mod(2310,p)*B[i]*mod(t,p),p)===0)
    .map(o=>[i,o]));
 if(!key)for(const p of primes){
  const r=Array.from({length:p},(_,j)=>j).filter(j=>!hits(p,j).length);
  if(!r.length){key='p'+p;break;}
  good.push(r);
 }
 if(key){killed[key]=(killed[key]??0)+1;continue;}
 if(!Number.isFinite(L+U))throw Error('unbounded case');
 let M=1,R=[0];
 for(let i=0;i<7;i++){
  const p=primes[i],r=new Set(good[i]);
  R=R.flatMap(a=>Array.from({length:p},(_,j)=>a+j*M).filter(t=>r.has(t%p))); M*=p;
 }
 let N=[0,0,0];
 for(const r of R)for(let t=r+M*Math.ceil((L-r)/M);t<=U;t+=M){
  N[0]++;
  if(primes.slice(7,12).some(p=>hits(p,t).length))continue;
  N[1]++;
  const p=primes.slice(12).find(p=>hits(p,t).length);
  if(p)exceptional.push([mask,t,p,hits(p,t)]);else N[2]++;
 }
 remaining.push([mask,R.length,...N]);
}
console.log(killed,remaining,exceptional);
```
