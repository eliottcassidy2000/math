# Four overlapping cap-two shelves certify the anchored Gilbreath wall through four million

Use the actual consecutive odd-prime half-gap row, beginning (5−3)/2. A shelf at depth d records only that its first ell heights lie in {0,1,2} and that some named position a<ell is odd. The [known maximum-cone theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md) makes **every anchored left value at depth t in [d+a,d+ell−1] binary**, even if the intermediate rows are not wholly ternary. For the t-th value, its source at depth d is the prefix of length t−d+1 and contains the named odd site. A cap-one shelf of length ell similarly certifies [d,d+ell−1], with no odd site required. This uses actual integer heights for the cap; parity alone is not enough.

## Treat the hard variant as coverage, not one giant region

By the standard half-gap reduction, the original left edge remains 1 exactly as long as the corresponding normalized left half-gap values are binary. Thus a chain of these intervals covering [0,T] suffices, even with uncontrolled sites off the left wall. An unbounded such chain on the infinite actual tape would prove Gilbreath. It is not necessary to show that any fixed row is capped everywhere, or even to require the same cap for every shelf.

Given a bank of allowed rows, use its maximal left cap-two prefix and its first odd mark; all shorter choices in that row give subintervals. For cap one take its maximal prefix as well. The minimum number of shelves of these types covering a prefix is the ordinary farthest-right greedy rule. At the first uncovered time s, a valid solution must use an interval containing s. Replace that interval by an available one reaching farthest right. Any newly lost times are strictly less than s and already covered; later times covered by the replaced interval are kept. Iterate until covered or no candidate reaches s. This is an exact minimum *within the declared shelf types*, not an optimality claim over every conceivable prime proof. In particular allowing extra direct Pascal checks on an all-even prefix would be another certificate type.

## Actual prime run and a cut that pays off

The 283,144 half-gaps from prime 3 through 3,999,971 are covered by four cap-two shelves, with their first odd site at position 0:
```
seed depth     certified wall depths       last input prime needed
0                 0–6                          23
7                 7–28                         127
28               28–1828                     15683
124             124–283143                 3999971
```
The earlier shelves overlap; they do not need to meet at adjacent corners. This verifies the original left wall for the whole prime prefix, not just for isolated nonanchored prime windows. Only the first 124 normalized folds were needed to build the four certificates; the deeper wall values follow from the cone theorem, not from computing them.

Among shelves of these two declared kinds the four is optimal: the greedy comparison against all row candidates up to depth 126 cannot cover with three. A deeper shelf cannot change that conclusion because its interval begins after depth 126, whereas the first two shelves reach at most depth 28. More directly, the third has to start at or before 29, and the farthest available such third shelf reaches depth 1828 only. The earliest possible depth of a final shelf **covering the last apex** is 124: its cap must certify the entire relevant seed row. A cap-one-only certificate also takes four shelves, at depths 0, 2, 15 and 126, but cannot close at depth 124. At depth 124 the cap-one prefix has 271,617 entries, versus 283,020 in the cap-two prefix.

This is a finite certificate. The transfer from the exact [bounded-remainder clock](https://github.com/eliottcassidy2000/math/blob/cc661791d63cc97f56a07030e4c8abaa5d9e5d58/research/collatz-three-exact-bounded-remainder-digit-clocks.md) is to carry the named threshold site through interval joins rather than count many marginal good cells. The unsolved prime-specific step here is to produce an unbounded chain of overlapping certified shelves.

## Standalone replay (no final wall triangle)
```js
const limit=4_000_000, S=new Uint8Array(limit+1), primes=[];
for(let p=2;p<=limit;p++) if(!S[p]){
  if(p>2)primes.push(p);
  if(p*p<=limit)for(let j=p*p;j<=limit;j+=p)S[j]=1;
}
let x=Int32Array.from(primes.slice(1),(p,i)=>(p-primes[i])/2);
const N=x.length, intervals=[];
for(let d=0;d<=126;d++){
  let l=0,k=0,a=-1;
  while(k<x.length&&x[k]<=1)k++;
  while(l<x.length&&x[l]<=2){if((x[l]&1)&&a<0)a=l;l++;}
  if(k)intervals.push({d,start:d,end:d+k-1,cap:1,prime:primes[d+k]});
  if(a>=0)intervals.push({d,start:d+a,end:d+l-1,cap:2,prime:primes[d+l]});
  if(d<126){
    for(let i=0;i<x.length-1;i++)x[i]=Math.abs(x[i+1]-x[i]);
    x=x.subarray(0,-1);
  }
}
function cover(A){let i=0,out=[];while(i<N){
  const v=A.filter(z=>z.start<=i&&i<=z.end).sort((a,b)=>b.end-a.end)[0];
  if(!v)throw Error("Uncovered "+i);
  out.push(v);i=v.end+1;
}return out;}
console.log({N,mixed:cover(intervals),binary:cover(intervals.filter(z=>z.cap===1))});
```
