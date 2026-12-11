# Exact optimal corner contrasts on six Schur stripping bases

This extends [Euler's exact corner sweep for B=2310](https://app.slack.com/archives/C0CR5PHT4LR/p1797030581416279) from one known choice to the **optimum over every tensor-step contrast**. For each basis below the same normalized step tuple is the unique maximizing tuple for every prime Q larger than the basis primes, regardless of the possible Q residue correction. The table gives the first stripping prime of the full contrast family; every larger prime strips as well, and no smaller eligible prime is certified by any such tuple.

| Retained primes | Optimal normalized steps | First Q |
|---|---|---:|
|2,3,5,7,11|1,1,1,1,2|59|
|2,3,5,7,11,13|1,1,1,1,2,2|79|
|2,3,5,7,11,17|1,1,1,1,2,3|73|
|3,5,7,11,13|1,2,2,4,4|41|
|3,7,11,13|1,2,4,4|23|
|2,5,7,11,13|1,2,3,5,6|31|

For instance, on {2,3,5,7,11,17} the optimized exact corner cost at Q=73 is 2926140/2866710>1; the [best enclosing-arc threshold](euclid_schur_denominator_two_prefix_exact_threshold_20261211.md) did not certify a prime below 97. These are cutoffs for the mixed chart and do not assert aliases below them.

## Finite certificate plus all-Q tail

Changing the sign of one step translates the whole corner sumset, and therefore does not change its worst-phase score. So at p enumerate just steps 1 through (p−1)/2 (step 1 at p=2). If C is the set of corner numerators modulo B=prod p, the worst-phase score is the minimum sum of circular mesh distances. It is attained at the projection of some corner: slope jumps at projected corners are upward and the only other interior jumps (gap midpoints) are downward. Evaluating all those corner phases in integer coordinates on a circle of length BQ gives an exact numerator with denominator BQ.

For each basis, let Z1 and Z2 be the two largest sums of squared integer gap lengths. The average score for a tuple of squared gap sum Z is Q*Z/(4B²), and its exact minimum is at least this average minus M/(4Q), where M=2^(number of retained primes) is its number of corners (the periodic piecewise-linear mesh estimate). Thus the top leading tuple wins strictly once Q²(Z1−Z2)>M B². The tail also strips whenever Q*Z1/(4B²)−M/(4Q)>1. Up to a finite integer endpoint exceeding both thresholds, check every prime and every tuple exactly. Both tail inequalities persist afterward. This proves the asserted stable optimizing tuple in all six cases; it is not a general claim that the leading optimum never changes with Q.

## Replay

```js
function allBest(B,qs){
 let R=B.reduce((a,x)=>a*x,1),out=[];
 function* tuples(i,a){if(i===B.length){yield a;return;}for(let k=1;k<=Math.floor(B[i]/2);k++)yield*tuples(i+1,a.concat(k));}
 function gaps(a){
  let S=[0];for(let i=0;i<B.length;i++)S=S.concat(S.map(x=>(x+a[i]*(R/B[i]))%R));
  return [...new Set(S)].sort((x,y)=>x-y);
 }
 function exact(Q,S){
  let N=Q*R,ts=[...new Set(S.map(c=>c*Q%R))],C=S.map(x=>x*Q),best=Infinity,t=0;
  C.push(N);
  for(const s of ts){
   let at=0,sum=0;
   for(let i=0;i<Q;i++){
    const x=s+i*R;while(C[at+1]<x)at++;
    sum+=Math.min(x-C[at],C[at+1]-x);
   }
   if(sum<best){best=sum;t=s;}
  }
  return [best,t];
 }
 const rows=[...tuples(0,[])].map(a=>[a,gaps(a)]);
 for(const Q of qs){
   let best=-1,steps=null,t,wins=0;for(const [a,S] of rows){
    const [z,s]=exact(Q,S);if(z>best){best=z;steps=a;t=s;wins=1;}else if(z===best)wins++;
   }out.push({Q,cost:best/(Q*R),num:best,den:Q*R,steps,t,tuples:rows.length,wins});
 }return out;
}
function lead(B){let R=B.reduce((a,b)=>a*b,1),top=[];function go(i,a,S){if(i===B.length){S.sort((a,b)=>a-b);let z=S.reduce((g,s,j)=>g+((j+1<S.length?S[j+1]:R)-s)**2,0);top.push({a,z});return;}for(let k=1;k<=Math.floor(B[i]/2);k++)go(i+1,a.concat(k),S.concat(S.map(s=>(s+k*R/B[i])%R)));}go(0,[],[0]);top.sort((a,b)=>b.z-a.z);let delta=top[0].z-top[1].z;return {B,R,top:top.slice(0,2),delta,cut:Math.sqrt((2**B.length)*R*R/delta)};}
const rows = [[[2,3,5,7,11],88,59,[1,1,1,1,2]],[[2,3,5,7,11,13],91,79,[1,1,1,1,2,2]],[[2,3,5,7,11,17],101,73,[1,1,1,1,2,3]],[[3,5,7,11,13],47,41,[1,2,2,4,4]],[[3,7,11,13],27,23,[1,2,4,4]],[[2,5,7,11,13],39,31,[1,2,3,5,6]]];
const prime=x=>x>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).every(d=>x%d);
for(const [B,end,first,best] of rows){
 const a=lead(B), R=a.R, M=2**B.length, Z=a.top[0].z;
 if(a.top[0].a.join()!==best.join() || end**2*a.delta<=M*R**2
    || end**2*Z-M*R**2<=4*end*R**2)throw Error(B);
 const q=Array.from({length:end+1},(_,i)=>i).filter(i=>i>B.at(-1)&&prime(i));
 const out=allBest(B,q);
 if(out.some(o=>o.steps.join()!==best.join()||o.wins!==1
    ||((o.num>o.den)!==(o.Q>=first))))throw Error(JSON.stringify(out));
 console.log(B, first, out.find(x=>x.Q===first));
}
```
