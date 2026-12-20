# Odd cap-nine Gilbreath runs: exact wheel ceilings 323, 299, 287

Lagrange's [wheel ceiling 367](https://github.com/eliottcassidy2000/math/blob/05b8b0d9444001f7d77716ac4e27552a4c3cdd9d/research/lagrange-gilbreath-odd-cap-nine-uniform-wheel-367.md) can be tightened by three more primes without making a primorial-sized array. A sorted prefix tree of residue phases uses the exact longest-path height at each parent as an upper bound for every descendant. This yields the following uniform and exact *wheel-model* ceilings:

| Wheel through prime | Maximum gaps | Maximizing phase tuples | One witness start in local half-index | Half-span |
|---:|---:|---:|---:|---:|
|23|367|2|11345|1723|
|29|323|2|11505|1563|
|31|299|2|10296|1487|
|37|287|2|7601|1387|

Thus every actual consecutive-prime run with gaps in {2,6,10,14,18} has at most **287 gaps**, at any height. For starts ≤37 one can check directly the maximum is three (23–37); for larger starts all marks avoid the wheel primes. No claim of an actual 287-gap run is made.

## Proof of exact pruning

On the half-integer index j with prime 2j+1, the wheel through 13 has a nine-site barrier at 4720–4728 in each period 15015. Every allowed gap has half-length at most 9, so a path lies in one cut period, starting at 4729, as in Lagrange's proof. All additional primes q exclude exactly one residue class of the local index. Every combination of these excluded classes is achieved by some translate of the base period by CRT. For a fixed tuple use the usual DAG recurrence D(i)=1+max(D(i−g)) over admitted positions and g∈{1,3,5,7,9}, with a starting vertex height zero and blocked entries −1. The maximum D is the exact longest path.

Adding a further excluded class only removes vertices. Hence its longest-path height cannot exceed the parent's. Sort all children at each node in decreasing height; once the next child is below the best completed leaf, discard it and all later siblings. This prunes no possible maximizer, including ties. The same exact state is cached across wheel depths. Through 29 only sixteen of the 7429 parent phases can match the final maximum, and scanning all their 29 children gives 464 child evaluations. Through 31 the sorted search visits 52 parent tuples, 36 extended tuples and 12 candidate leaves (including ties that were superseded). Through 37 it visits 86,65,45,22 at successive depths. All unvisited leaves have strictly lower parent bound.

Maximizing phase tuples:
- Through 29: (1,14,0,12), (6,14,14,2).
- Through 31: (9,0,14,5,1), (15,9,0,9,20).
- Through 37: (8,8,6,9,3,33), (12,15,12,12,7,33).

The exact recurrence gives a witness by traceback at every retained maximum (the replay prints the word). The phase tuple specifies holes for primes 17,19,23,29,31,37, as far as the given depth.

## Self-contained replay
```js
const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}
const A=[];
for(let a=0;a<17;a++)for(let b=0;b<19;b++)for(let c=0;c<23;c++){
 const R=[a,b,c];A.push({R,...scan(R)});
}
A.sort((a,b)=>b.max-a.max);
if(A[0].max!==367)throw Error("base");
const cache=new Map();
function children(R){
 const key=R.join(',');if(cache.has(key))return cache.get(key);
 let a=[];for(let j=0;j<Q[R.length];j++){let r=[...R,j];a.push({R:r,...scan(r)});}
 a.sort((a,b)=>b.max-a.max);cache.set(key,a);return a;
}
for(let depth=4;depth<=6;depth++){
 let best=0,winners=[],tested=Array(depth).fill(0);
 function walk(list){
  for(const z of list){
   if(z.max<best)break;
   const k=z.R.length;tested[k-1]++;
   if(k===depth){
    if(z.max>best){best=z.max;winners=[];}
    const {end}=scan(z.R);let p=end,w=[];
    while(D[p]>0){
     let g=G.find(g=>p>=g&&D[p-g]===D[p]-1);w.push(g);p-=g;
    }
    winners.push({R:z.R,max:best,start:p+cut,span:end-p,word:w.reverse().join("")});
   }else walk(children(z.R));
  }
 }
 walk(A);
 if(best!==[323,299,287][depth-4]||winners.length!==2)throw Error("ceiling");
 console.log(Q[depth-1],best,winners,tested);
}
```

## Three archival connections

- [Petersen pairing fibers and elliptic branches](https://github.com/eliottcassidy2000/math/commit/14c0bbf8f127f4d343443f4b461dae0845686ab1): preserve branch identity and upper bounds of lifted cycles rather than pooling all phases. Here the upper bound descends monotonically through each phase's children.
- [Ribbon periodic barrier](https://github.com/eliottcassidy2000/math/commit/93931308d912701ddae8c3e31be7552b084171d0): a fixed periodic obstruction converts an unbounded structure to a cut cell. The nine-site barrier is exact even after arbitrary extra primes.
- [Smith stages via character-tree pruning](https://github.com/eliottcassidy2000/math/commit/7853082b20ada81d99093a6a7d0aef96d3513ca5): retain a sufficient prefix observable, prune only whole subtrees with certified bounds. Here the exact height is that observable.

This is a finite modulus calculation with an all-height implication within the specified gap alphabet. It does not prove the prime-2 wall or handle unrestricted gaps.
