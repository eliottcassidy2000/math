# Optimal three-flag cyclic readout at arbitrarily large clock lengths

The [24-flag cyclic banks](https://github.com/eliottcassidy2000/math/blob/61c1ae13df1a371562931351079638a25c632857/research/weil-gilbreath-24-flag-three-local-cyclic-distances-five-through-nine.md) meet the singleton-incidence bound by using no compulsory direct checks. The same stencils work at arbitrary larger sizes, with the exact eligibility below. This is a fixed linear readout theorem: it applies to every flag classifier with no nonzero binary translation preserving its pass set, not just to the named finite toll flags.

| Minimum distance d | Exact number of queries | Clock lengths m using the displayed stencils |
|---:|---:|---|
| 5 | 5m/3 | multiples of 3, m≥21, except 30 |
| 6 | 2m | every m≥13 |
| 7 | 7m/3 | multiples of 3, m≥15 |
| 8 | 8m/3 | multiples of 3, m≥12 |
| 9 | 3m | every m≥10 |

No queries repeat and all have width three on these lengths. The exclusions outside the table concern this specific stencil family, not every possible code. The [systematic shore construction](https://github.com/eliottcassidy2000/math/blob/cac9292e3e602e828871a12d8f2f2948ac8ef4da/research/gilbreath-three-local-two-flag-deletion-sharp-budget.md) is a different model: it keeps a direct read of every flag. Here the only lower bound is that every flag must occur in at least d queries; the total thus cannot beat ceil(md/3), which the table attains.

## Stencils, states, and the finite reduction

Use the same cyclic stencils C_(a,b)(x)_i=x_i XOR x_(i−a) XOR x_(i−b) as in the 24-flag note. At d=5 choose C_(1,3) everywhere and C_(1,11) at i≠0 mod 3. At d=6 choose C_(1,3) and C_(4,9) everywhere. At d=7,8,9 add C_(1,2) at i=0 mod 3, i=0 or 1 mod 3, or everywhere respectively. Each flag has exactly d incidences on the eligible lengths, and a single nonzero flag attains distance d if there is a lower bound for all nonzero words.

An input word on Z/m becomes a closed walk of length m in a finite weighted trellis: store its previous nine bits (eleven at d=5), and the phase modulo three if reports are punctured. Appending a bit shifts this state; the edge weight is the number of the selected stencil outputs that equal one at that site. The physical cyclic output weight is exactly the weight of the walk. All walks of length m with closed register and phase arise from the cyclic words, even at shorter m; the previous bits then repeat as necessary.

A nonzero closed walk that visits a zero register (any phase) contains a nonzero excursion from zero to zero, possibly cyclically rotating the starting site. Finite shortest path on the trellis gives minimum excursion weight exactly d in each of the five cases. A closed walk that avoids zero uses a positive-weight edge, because the zero-cost graph restricted to nonzero registers is acyclic. If s edges have positive weight and the total is below d, then s≤d−1. If J is the longest run of restricted zero-cost edges, such a walk can have length at most (J+1)(d−1). So the infinitely many clock lengths reduce to one bounded finite calculation:

| d | Longest zero-cost run J | Check bound (J+1)(d−1) | Last exceptional short length |
|---:|---:|---:|---:|
| 5 | 13 | 56 | 30 |
| 6 | 8 | 45 | 12 |
| 7 | 7 | 48 | 12 |
| 8 | 5 | 42 | 9 |
| 9 | 5 | 48 | 9 |

At d=5 the complete short exception list at lengths divisible by three is 3,6,9,12,15,18,30; the isolated wrap failure at 30 is real despite the successful 21,24,27 checks. The dynamic program in the replay minimizes the weight of a length-j walk avoiding zero for every starting register and checks its returned register at each allowed length. At each step it retains only costs below d; discarded individual states cannot contribute a sub-target return because weights are nonnegative. At larger m the zero-run bound rules out all low-weight returns without a growing computation.

This reuses the [clock/cokernel distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md), the [explicit guard idea](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) (zero register guard vs nonzero cycles), and [observation-layer fault accounting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md). It is not an arithmetic bound on which toll flags actual primes need, nor an extension of the prime endpoint.

## Exact replay
```js
function examine(K,d,P=1){
 const H=Math.max(...K.map(x=>x[1])),S=2**H,M=S-1,J=P*S;
 const T=Array.from({length:J},(_,j)=>{const phase=j/S|0,s=j&M;return [0,1].map(b=>[
    ((phase+1)%P)*S+((2*s+b)&M),
    K.reduce((w,[u,v,mask])=>w+((mask>>phase&1)?b^((s>>(u-1))&1)^((s>>(v-1))&1):0),0)
 ]);});
 const max0=new Int16Array(J).fill(-1),busy=new Uint8Array(J);
 function dfs(s){
   if(max0[s]>=0)return max0[s];if(busy[s])throw Error('zero cycle');
   busy[s]=1;let v=0;
   for(const[t,w]of T[s])if((t&M)&&w===0)v=Math.max(v,1+dfs(t));
   busy[s]=0;return max0[s]=v;
 }
 let L=0;for(let s=0;s<J;s++)if(s&M)L=Math.max(L,dfs(s));
 let excursion=1000;
 // Bellman relaxation below the claimed distance, starting via any first nonzero edge.
 const N=new Int16Array(J).fill(1000);
 for(let a=0;a<P;a++){const [t,w]=T[a*S][1];N[t]=Math.min(N[t],w);}
 for(let it=0;it<J;it++){
   let changed=false;
   for(let s=0;s<J;s++)if((s&M)&&N[s]<1000)for(const[t,w]of T[s]){
     const x=N[s]+w;if(!(t&M))excursion=Math.min(excursion,x);
     else if(x<N[t]){N[t]=x;changed=true;}
   }
   if(!changed)break;
 }
 const B=(L+1)*(d-1),v=new Int16Array(B+1).fill(d);
 for(let start=1;start<S;start++){
   let a=new Int16Array(J).fill(d),z=new Int16Array(J);a[start]=0;
   for(let i=1;i<=B;i++){
     z.fill(d);const off=((i-1)%P)*S;
     for(let s=off+1;s<off+S;s++)if(a[s]<d)for(const[t,w]of T[s]){
        if(t&M)z[t]=Math.min(z[t],a[s]+w);
     }
     if(i%P===0)v[i]=Math.min(v[i],z[start]);
     [a,z]=[z,a];
   }
 }
 return {L,B,excursion,low:[...v].map((w,i)=>[i,w]).filter(([i,w])=>w<d)};
}
const K=[[1,3,7],[4,9,7]];
const fixtures=[[[[1,3,7],[1,11,6]],5,3],[K,6,1],[[...K,[1,2,1]],7,3],[[...K,[1,2,3]],8,3],[[...K,[1,2,7]],9,1]];
const got=fixtures.map(v=>examine(...v));
const expected=[{"L":13,"B":56,"excursion":5,"low":[[3,2],[6,2],[9,3],[12,4],[15,2],[18,4],[30,4]]},{"L":8,"B":45,"excursion":6,"low":[[1,2],[2,2],[3,2],[4,4],[5,4],[6,2],[7,4],[8,4],[9,4],[10,4],[11,4],[12,4]]},{"L":7,"B":48,"excursion":7,"low":[[3,3],[6,3],[9,5],[12,6]]},{"L":5,"B":42,"excursion":8,"low":[[3,4],[6,4],[9,6]]},{"L":5,"B":48,"excursion":9,"low":[[1,3],[2,3],[3,4],[4,5],[5,7],[6,5],[7,7],[8,8],[9,7]]}];
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
console.log(got);
```

## One replacement stencil covers every multiple of three from 18

The [individual repairs at 18 and 30](https://github.com/eliottcassidy2000/math/blob/7f00f38c9d4780dc3f8dada65d9f95d0f9d41422/research/ramanujan-gilbreath-cyclic-distance-five-repair-at-18-and-30.md) use the punctured stencils (4,11) and (1,8), respectively. In fact the **same** second stencil (4,11), with the whole (1,3) cycle retained, works for **every** m divisible by 3 with m≥18. The offsets 0,4,11 give the balanced phase counts. The same trellis gives bound 56 and excursion cost five; the only avoiding-zero sub-target lengths are 3,6,9,12,15. Thus no arithmetic exception remains for this replacement stencil, and no separate local inversion at each new length is needed. The original (1,11) stencil's exception list above is unchanged.

```js
const replacement=examine([[1,3,7],[4,11,6]],5,3);
if(JSON.stringify(replacement)!=='{"L":13,"B":56,"excursion":5,"low":[[3,2],[6,2],[9,3],[12,4],[15,4]]}')throw Error(JSON.stringify(replacement));
```
