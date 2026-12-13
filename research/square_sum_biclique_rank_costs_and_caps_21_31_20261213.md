# Exact square-sum biclique caps: new size and rank frontiers

This starts from [Gauss’s rank-three census](https://github.com/eliottcassidy2000/math/blob/f4019938a9995630a7b2282eacb6c1fba5c02a6c/research/gauss_exact_ranked_square_sum_rerooting_caps_20261213.md), the [ordinary caps through twenty](https://github.com/eliottcassidy2000/math/commit/84b9f55a46fa9b7caab2a16762856a16d3cb5eb1), and the atlas’s [three-factor windows](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0aebbe4972239579ae2406ff1ad75cf77dd78b/abstract-concepts/gauss-three-factor-windows-ordered-square-bicliques.md). All caps here require inducedness, not rainbow sums or a margin. The first two columns below address distinct questions.

- Worst prescribed order: 4,129 for three leaves (Gauss), **26,101 for four**, and **72,325 for five**. The worst type in all three cases puts every leaf below both hubs.
- For this all-below type alone the next exact caps are **207,241 for six** and **400,419 for seven**. No claim about the worst rank type at six or seven is made here.
- Ordinary caps for k=21,…,31:
  - 21: 234,177 (hubs 79, 40399)
  - 22: 284,054 (hubs 35, 60515)
  - 23: 367,201 (hubs 35, 60515)
  - 24: 426,401 (hubs 8, 110888)
  - 25: 498,357 (hubs 79, 40399)
  - 26: 573,041 (hubs 8, 110888)
  - 27: 651,241 (hubs 8, 110888)
  - 28: 746,417 (hubs 79, 221839)
  - 29: 872,277 (hubs 79, 221839)
  - 30: 908,130 (hubs 79, 221839)
  - 31: 1,225,370 (hubs 79, 221839)
- The same chosen hubs and nested leaves attain each exact ordinary cap at **28,29,30,31**, after the earlier 15–20 run. The hubs are (79,221839). The gap 40320 appears both at the hardest five-leaf rank and at ordinary 21 and 25, while gap 110880 appears at the all-below six-leaf minimum and ordinary 24,26,27. These are exact gap coincidences under different translations, not persistence claims. In the all-below witnesses through seven the smaller hub is placed just above half the largest lower-root square; the last leaf differs from it by 1 for k=5,6 and by 2 for k=7.

## Gap windows and proof of the finite cutoffs

Fix d=b−a for smaller hub a and larger hub b, and let L consist of the sorted lower squares u² in representations d=v²−u². A common neighbor is x=u²−a. If the least positive neighbor corresponds to index j in L, then a is in the half-open window [L[j−1],L[j]) (using lower bound 1 at j=0). Any k leaves strictly below an exclusive cap C require L[j+k−1]−a<C. If all k are below the smaller hub, they also require L[j+k−1]<2a. These inequalities give a finite interval of possible a directly, before trying any leaf assignments. In a prescribed rank type (i,j,k), assign the chosen leaves to the three bands x<a, a<x<b, x>b; their orders within each band are forced upon sorting. Discard a whenever a+b is square, and discard a leaf choice whenever its sum with a previously selected leaf is square. This is exhaustive: all original constraints are now counted, including hub collisions and leaf-leaf nonedges.

The replay runs at N equal to the claimed witness cap, and checks the existence of a witness with labels at most N and the nonexistence of one strictly below. Lower-root candidates use v²≤2N−1 because vertices are distinct. First count representations of every d, then only store the lists with k or more; no table of all translations is required. This is a finite proof for the listed targets, not an extrapolation.

```js
function bank(N,low){
 const M=Math.floor(Math.sqrt(2*N-1)),cnt=new Uint16Array(N),sq=new Uint8Array(2*N+1);
 function pairs(emit){for(let v=1;v<=M;v++){const B=v*v;sq[B]=1;
  for(let u=v-1;u>=2;u--){const A=u*u,d=B-A;if(d>=N)break;emit(d,A);}
 }}
 pairs(d=>cnt[d]++);const L=new Map();
 for(let d=1;d<N;d++)if(cnt[d]>=low)L.set(d,[]);
 pairs((d,x)=>L.get(d)?.push(x));
 return {L,sq};
}
function solve(N,k,type,{L,sq}){
 let best=N+1,W=null;
 for(const [d,U] of L){if(U.length<k||d>=best)continue;
  for(let j=0;j<=U.length-k;j++){
   let min=Math.max(j?U[j-1]:1,U[j+k-1]-best+1);
   if(type?.[0]===k)min=Math.max(min,Math.floor(U[j+k-1]/2)+1);
   const max=Math.min(U[j]-1,best-d-1);
   for(let a=min;a<=Math.min(max,best-d-1);a++){
    if(U[j+k-1]-a>=best||sq[2*a+d])continue;
    const b=a+d, bands=type?[[],[],[]]:[[]], need=type??[k];
    for(let t=j;t<U.length;t++){
     const x=U[t]-a;if(x>=best)break;
     if(x!==a&&x!==b)bands[type?(x<a?0:x<b?1:2):0].push(x);
    }
    if(need.some((z,i)=>bands[i].length<z))continue;
    const P=[];
    function go(i,s,left){
     if(b>=best)return;
     if(i===need.length){best=Math.max(b,...P);W=[a,b,...P];return;}
     if(left===0){go(i+1,0,need[i+1]);return;}
     for(let h=s;h<=bands[i].length-left;h++){
      const x=bands[i][h];if(x>=best)break;
      if(P.some(y=>sq[x+y]))continue;
      P.push(x);go(i,h+1,left-1);P.pop();
     }
    }
    go(0,0,need[0]);
   }
  }
 }
 if(W){
  if(W.length!==k+2||new Set(W).size!==W.length||W.some(x=>x<=0||x>best))throw Error("labels");
  for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){
   if(Number.isInteger(Math.sqrt(W[i]+W[j]))!==(i>=2&&j<2))throw Error("graph");
  }
  if(type&&[W.slice(2).filter(x=>x<W[0]).length,W.slice(2).filter(x=>x>W[0]&&x<W[1]).length,W.slice(2).filter(x=>x>W[1]).length].join()!=type.join())throw Error("rank");
 }
 return {best,W};
}
const ord=[[21,234177],[22,284054],[23,367201],[24,426401],[25,498357],[26,573041],[27,651241],[28,746417],[29,872277],[30,908130],[31,1225370]];
const BK=bank(ord.at(-1)[1],21);
for(const [k,n] of ord)if(solve(n,k,null,BK).best!==n)throw Error("ordinary "+k);
const rr=[[4,[5832,2109,528,283,481,2593,769,274,483,1618,898,1809,7129,4129,26101]],[5,[13827,5832,2109,778,675,1441,5866,2593,769,673,1443,3186,1618,2509,3124,11936,7129,6393,28513,26101,72325]]];
for(const [k,V] of rr){let x=0;const L=bank(Math.max(...V),k);
 for(let i=0;i<=k;i++)for(let j=0;j<=k-i;j++){const n=V[x++];if(solve(n,k,[i,j,k-i-j],L).best!==n)throw Error("rank "+k);}
}
for(const [k,n] of [[6,207241],[7,400419]])if(solve(n,k,[k,0,0],bank(n,k)).best!==n)throw Error("below "+k);
```

In the rank table encoded in the replay, entries are in lexicographic order of (leaves below, between, above). For the hardest four- and five-leaf orders explicit witnesses are
- k=4: `5941, 26101, 143, 1455, 4875, 5940` (hubs first).
- k=5: `32005, 72325, 36, 7199, 12939, 27531, 32004` (hubs first).
