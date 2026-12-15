# Exact one-lie frontier for the weighted-interval cooling date

Extend [the sharp one-read weighted cooling-date decoder](https://github.com/eliottcassidy2000/math/blob/841b45c76f8e3ba8dc3180e9690449c80463cc4e/research/heraclitus_gilbreath_248_gap_weighted_interval_sharp_alphabet_20261215.md). This prices the exact date, not the single breach, the satellite panel, or the full unrestricted right-edge state. Use the supplied 29-site possible completions at depth 172. One reply may be an arbitrary wrong integer. Repetition is allowed, and each read is a contiguous positive-integer weighted sum with coefficient ceiling M.

| Coefficient ceiling M | Minimum fixed reads | Minimum adaptive reads |
|---:|---:|---:|
| 1 | 8 | 6 |
| 2 | 5 | 4 |
| 3, 4 or 5 | 4 | 4 |
| ≥6 | 3 | 3 |

Thus allowing weights only up to 2 cuts the adaptive worst case from six reads to four. For a fixed four-read bank, coefficients up to 3 are necessary and sufficient. Three reads of any kind still need coefficient ceiling 6.

## Reduce the read model without dropping nuisance freedom

Index the depth-172 switches a,d,b,c at +44,+46,+48,+50, respectively. Actual heights at the four sites are 0,0,4,4. Subtract all known constants including the reference heights and divide by four; the answer for weights (A,D,B,C) is A a + D d − B b − C c. The date in mask order a+2b+4c is
```
199 190 187 185 190 187 190 187
```
and is independent of d. For a lower bound, freeze all other switches in the original allowed patch. Then all possible weighted interval probes restrict to contiguous positive support on these four variables, or a constant read. For the upper bound actually take those intervals (giving the fixed sites between them weight 1). Thus the reduced problem has the same optimum. There are only 16 states. An answer not in the clean alphabet expends the lie, so its exact off-alphabet value matters no further.

As explicit fixed banks, in the order (A,D,B,C) one may use:
```
M=1: 1000 ×3, 0010 ×2, 0011 ×2, 0001.
M=2: 1200 ×2, 1212 ×2, 0012.
M=3: 1200, 1113, 1231, 1323.
M=6: 1623 ×3 (or the three different clean decoders 1623, 1356, 2146).
```
For M=2 the four-read adaptive rule starts with 1200. The replay below builds the decision policy for every possible following answer (including an off-alphabet answer).

Three adaptive reads cannot work unless its first read on its own distinguishes the dates. Otherwise choose two different-date states giving the same truthful first answer. Two remaining adaptive reads cannot resolve them with one wrong answer: choose the second answer truthful for the first state and the third truthful for the second state along that common answer path. Therefore the first read must have the known clean ceiling ≥6. Two reads cannot work at any ceiling by the same argument without the common first step.

## Reproducible exact search

For fixed queries, the 33 different signed differences (up to negation) between states with distinct dates must each be seen by at least three probes. A finite multicover search makes this test exact. For adaptive queries, maintain bitsets U,V of consistent states that used zero or one error. For a clean cell B of a probe partition, update to (U∩B, (V∩B)∪(U\B)). Also try B=empty for an off-alphabet answer. Terminate when all surviving states report one date. Refining a partition never hurts, even with an adversary: coarsening the fine replies for a hypothetical decoder cannot make more than one wrong reply. This justifies dropping dominated partitions. Likewise a superset of separated cross-date pairs dominates for fixed banks.

```js
const dates=[199,190,187,185,190,187,190,187];
const X=Array.from({length:16},(_,i)=>({v:[i&1,i>>3&1,-(i>>1&1),-(i>>2&1)],y:dates[i&7]}));
const cells=[...new Set(dates)].map(y=>X.reduce((s,x,i)=>s|(x.y===y?1<<i:0),0));
const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0);
const D=new Map();
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(X[i].y!==X[j].y){
 let q=X[i].v.map((x,k)=>x-X[j].v[k]);if(q.find(Boolean)<0)q=q.map(x=>-x);D.set(q.join(),q);
}
const diff=[...D.values()],T=(1n<<BigInt(diff.length))-1n,F=65535;
function banks(M){
 const counters=[];
 for(let l=0;l<4;l++)for(let r=l;r<4;r++){
  let q=[0,0,0,0];
  function step(i){
   if(i<=r){for(let w=1;w<=M;w++){q[i]=w;step(i+1)}return;}
   const partitions=new Map();X.forEach((x,j)=>{const z=dot(q,x.v);partitions.set(z,(partitions.get(z)||0)|(1<<j));});
   let s=0n;diff.forEach((d,j)=>{if(dot(q,d)!==0)s|=1n<<BigInt(j);});
   counters.push({q:q.slice(),s,partition:[...partitions.values()].sort((a,b)=>a-b)});
  }step(l);
 }return counters;
}
function fixed(rows,h){
 let P=[...new Map(rows.map(q=>[q.s,q])).values()];
 P=P.filter(q=>!P.some(w=>w.s!==q.s&&(w.s&q.s)===q.s));
 let seen=new Set();
 function f(i,k,s1,s2,s3){
  if(s3===T)return true;if(!k||k===1&&s2!==T||k===2&&s1!==T)return false;
  const key=[i,k,s1,s2,s3].join();if(seen.has(key))return false;
  for(let j=i;j<P.length;j++){const s=P[j].s;if(f(j,k-1,s1|s,s2|(s1&s),s3|(s2&s)))return true;}
  seen.add(key);return false;
 }return f(0,h,0n,0n,0n);
}
function adaptive(rows,h){
 let Q=[...new Map(rows.map(q=>[q.partition.join(),q])).values()];
 Q=Q.filter(a=>!Q.some(b=>a!==b&&b.partition.every(m=>a.partition.some(k=>(m&k)===m))));
 const cache=new Map(),policy=new Map();
 function f(U,V,k){
  const S=U|V;if(!S||cells.some(m=>(S&m)===S))return true;if(!k)return false;
  const key=(U*65536+V)*10+k;if(cache.has(key))return cache.get(key);
  for(const q of Q)if([...q.partition,0].every(m=>f(U&m,(V&m)|(U&~m),k-1))){
   policy.set(key,q.q);cache.set(key,true);return true;
  }
  cache.set(key,false);return false;
 }return [f(F,0,h),policy];
}
const Fhist=[8,5,4,4,4,3],Ahist=[6,4,4,4,4,3];
for(let M=1;M<=6;M++){
 const m=Fhist[M-1],h=Ahist[M-1],P=banks(M),[win,policy]=adaptive(P,h);
 if(!fixed(P,m)||fixed(P,m-1)||!win||adaptive(P,h-1)[0])throw Error(M);
 console.log({M,fixed:m,adaptive:h,first:policy.get(F*655360+h)});
}
```
This is a finite, supplied-envelope theorem. It does not prove the envelope, a future rate on the primes, or an unrestricted Gilbreath result.
