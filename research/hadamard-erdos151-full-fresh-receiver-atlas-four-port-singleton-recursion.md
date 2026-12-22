# Complete residual fresh-receiver atlas: singleton four-port transfer returns to the same four marked charts

This extends [the 352 exact two-page transfer exclusions](https://github.com/eliottcassidy2000/math/blob/d514e3a295e94993e6010082a8115d4ad0d8ebd0/research/kaczynski-erdos151-fresh-two-page-receiver-complete-352-bank.md) and [the one-high-page shape classification](https://github.com/eliottcassidy2000/math/blob/0bbedb130f3433511d8714fb9504104d9845dcd4/research/kaczynski-erdos151-one-high-page-fresh-receiver-six-odd-wheel-shapes.md) to **all** local residual links of maximum degree 4 and order <=8. The transfer itself is in [the isolated high triangle singleton-source decoder](https://github.com/eliottcassidy2000/math/blob/1253b711fd0b1e7e4fcd51c4084406131b752765/research/hadamard-erdos151-isolated-high-triangle-full-singleton-fresh-receiver.md).

Suppose h is a genuinely fresh receiver, adjacent to removed private z but not the original central triangle, with k shared marked neighbors P. Its residual link G_h-z has at most eight vertices. P is independent (indeed all 352 source rows have independent marks). Since the full page cap is four, marked vertices have residual link degree <=3; unmarked sites have residual degree <=4. In a minimal obstruction the full link is hostile, i.e. minimum equal-color edge count over all bipartitions >=2. Add a site named z adjacent exactly to P to test this condition. A candidate fails to repair precisely if its nonempty projection lies inside the actual source's forbidden bank.

## Complete lower tariffs

Enumerate all unlabeled triangle-free graphs of max degree <=4 through order 8, by adding a vertex joined to an independent set and retaining a canonical degree-sorted adjacency code. Every valid graph has such a deletion. The counts at n=2..8 are 2,3,7,14,37,100,357, totaling 520 graphs. Their frozen sign choices total 462,585. The nested maximum-degree-three list has 314 graphs and 84,441 sign choices.

Treat every frozen signing, every independent mark subset of size k with residual degree <=3, and every mark permutation. All source forbidden banks pin at least one bit, so a candidate bank without a forced coordinate can be safely skipped. For each source class, the following are minima on any residual link that can trap its bank, including the hostile-full-link filter. Columns are source multiplicity, minimum residual order, minimum number of residual degree >=3 sites, and number of source rows which can trap a *subcubic residual*:

    k | bad-word count | source rows | min n | min high | subcubic possible
    2       1             16            7        1           16
    3       1            112            7        2          112
    3       2             64            7        1           64
    3       3             24            7        1           24
    4       1             56            8        4            0
    4       2             56            8        2           56
    4       3             24            8        1           24

Minima are over the explicitly relaxed local geometry; no claim of global realizability. In particular:
* Every fresh receiver of degree <=7 is repairable (residual n<=6).
* Every four-port fresh receiver of degree <=8 is repairable.
* The **56 singleton four-port rows** require a nine-neighbor h, at least four residual degree >=3 sites, a degree-4 site outside P, and at least one degree-3 site IN P. In the original graph h has at least three distinct incident four-page edges: h-z, h to that marked site, and h to the nonmarked degree-4 site. Hence a vertex of at most two four-page edges cannot block this singleton transfer.

## Exactly the same four marked charts recur

For the singleton four-port case, exactly four residual graph shapes and six independent-mark selections occur in the complete local atlas. Canonicalizing the full h link with its distinguished z yields the four known marked-root IDs **2514096,2514160,2514352,2514416**. They are precisely the old z-root singleton charts, not a new series of types. The six raw configurations (adjacency bit rows then mark indices) are:

    [16,192,192,160,161,88,38,30]     [0,1,2,5]
    [192,192,160,80,168,84,43,23]     [0,1,3,5]
    [192,192,160,80,168,84,43,23]     [0,1,2,4]
    [192,192,24,164,164,88,35,27]     [0,1,2,5]
    [192,192,176,176,76,76,51,15]     [0,1,4,5]
    [192,192,176,176,76,76,51,15]     [0,1,2,3]

There is also a direct reason for the marked ID recurrence: if the four-port forbidden word is singleton, it always has Hamming weight two (words 5,6,9,10); since an actual external coloring exists, the star projection is exactly this singleton. The earlier marked-link atlas is complete for any four-page edge of a minimal degree-nine obstruction and already proves precisely those four types support weight-two singleton projections, with the *entire* eight-bit star uniquely determined. The fresh h therefore returns to the same exact marked-star state that began the transfer. This is a literal recursive structural restriction. It is not a claim that the next step always uses a singleton, that it is fresh relative to all earlier centers, or that a cycle is impossible. Those remain the next global tests.

## Standalone replay

The following code regenerates the source banks and graph atlas, then tests all marked projections. It computes permitted frozen signings by subset enumeration for each complete star instead of testing all signs against all stars, and closes the forbidden masks under port permutations. The profile stores witnesses as well as minimums; high degree refers to residual degree. The known P independence and the maximum page cap are imposed before comparing projections.

```js

const edgeId=(n,i,j)=>i*n+j; // only graph matrices encoded adjacency bit rows
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function canon(A){
 let n=A.length,groups=new Map(),deg=A.map(x=>x.toString(2).replaceAll("0","").length);
 for(let i=0;i<n;i++){if(!groups.has(deg[i]))groups.set(deg[i],[]);groups.get(deg[i]).push(i)}
 let P=[[]];for(let g of [...groups.keys()].sort((a,b)=>a-b)){let q=perms(groups.get(g));P=P.flatMap(p=>q.map(r=>p.concat(r)))}
 let min=Infinity,best;for(let p of P){let c=0,z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)c|=((A[p[i]]>>p[j])&1)<<z;if(c<min){min=c;best=p}}
 return [min,best.map(i=>best.reduce((s,j,k)=>s|(((A[i]>>j)&1)<<k),0))];
}
function graphs(maxd){
 let L=[[0]],all=[[],L];
 for(let n=2;n<=8;n++){
   let M=new Map();
   for(let A of L)for(let p=0;p<1<<(n-1);p++){
    if(p.toString(2).replaceAll("0","").length>maxd)continue;
    if(A.some((r,i)=>(p>>i&1)&&((p&r)||r.toString(2).replaceAll("0","").length>=maxd)))continue;
    let B=A.map((r,i)=>r|((p>>i&1)<<(n-1)));B.push(p);let [c,C]=canon(B);if(!M.has(c))M.set(c,C)
   }
   L=[...M.values()];all.push(L)
 }
 return all;
}

function sourceRows(){
 let R=[];
 for(let A of [[2,9,9,14],[6,9,9,14],[9,9,10,14],[9,9,14,14]]){
 let E=[[4,5],[4,6]];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(A[u]>>v&1)E.push([u,v+4]);
 for(let c=0;c<1<<E.length;c++){
 let X=[];for(let x=0;x<256;x++)if(E.every(([u,v],i)=>!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
 let Q=[...new Set(X.map(x=>x&15))];
 if(Q.length!==1||Q[0].toString(2).replaceAll("0","").length!==2)continue;
 for(let h=4;h<8;h++){
 let P=E.filter(e=>e.includes(h)).map(([u,v])=>u===h?v:u),bad=0;
 for(let w=0;w<1<<P.length;w++){
 let ok=false;
 for(let x=0;x<256&&!ok;x++){
 if(x>>h&1||(x&15)===Q[0])continue;
 if(E.some(([u,v],i)=>u!==h&&v!==h&&(x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1)))continue;
 for(let k=0;k<2;k++)if(P.every((v,j)=>(x>>v&1)!==k||(w>>j&1)!==k))ok=true;
 }
 if(!ok)bad|=1<<w;
 }
 let g=0,b=0;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++,b++)if(E.some(([u,v])=>(u===P[i]&&v===P[j])||(v===P[i]&&u===P[j])))g|=1<<b;
 R.push({A,h,P,bad,g,k:P.length})
 }
 }
 }
 return R;
}

function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function scan(G,R){ const witnesses=new Map();
 const targets={2:new Map(),3:new Map(),4:new Map()};
 for(let r of R)for(let p of perms([...Array(r.k).keys()])){
 let m=0;for(let w=0;w<1<<r.k;w++)if(r.bad>>w&1)m|=1<<p.reduce((s,v,i)=>s|((w>>v&1)<<i),0);
 for(let a=m;a;a=(a-1)&m){
 if(!targets[r.k].has(a))targets[r.k].set(a,new Set());
 targets[r.k].get(a).add([r.k,r.bad].join(","))
 }}
 let hits=new Map(),signs=0,graphs=0;
 for(let n=2;n<=8;n++)for(let A of G[n]){
  graphs++;
  let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
  let X=Array.from({length:1<<E.length},()=>[]);
  for(let x=0;x<1<<n;x++){let base=0,free=0;for(let i=0;i<E.length;i++){let [u,v]=E[i];if((x>>u&1)===(x>>v&1))base|=((x>>u&1)^1)<<i;else free|=1<<i}
  for(let a=free;;a=(a-1)&free){X[base|a].push(x);if(!a)break}
  }
  let P=[];for(let s=1;s<1<<n;s++){let k=s.toString(2).replaceAll("0","").length;if(k<2||k>4||A.some((r,i)=>(s>>i&1)&&((r&s)||r.toString(2).replaceAll('0','').length>=4)))continue;let p=[...Array(n).keys()].filter(i=>s>>i&1),words=Array.from({length:1<<n},(_,x)=>p.reduce((z,j,i)=>z|((x>>j&1)<<i),0));let min=100;for(let x=0;x<1<<n;x++){let cost=E.filter(([u,v])=>((x>>u&1)===(x>>v&1))).length;let z=p.filter(i=>!(x>>i&1)).length;min=Math.min(min,cost+Math.min(z,k-z));}if(min>=2)P.push({p,k,words})}
  for(let c=0;c<X.length;c++){signs++;let S=X[c];if(!S.length)continue;
   let and=(1<<n)-1,or=0;for(let x of S){and&=x;or|=x}let pinned=and|(((1<<n)-1)^or);if(!pinned)continue;
   for(let {p,k,words} of P){if(!p.some(i=>pinned>>i&1))continue;
    let B=0;for(let x of S)B|=1<<words[x];
    if(targets[k].has(B))for(let key of targets[k].get(B)){
      if(!hits.has(key))hits.set(key,{n,A,E,c,p,B,count:0});hits.get(key).count++;let deg=A.map(r=>r.toString(2).replaceAll('0','').length), hi=deg.filter(d=>d>=3).length, marked=p.filter(i=>deg[i]>=3).length;let info=witnesses.get(key)??{minN:99,minHi:99,minMarked:99,profiles:new Set(),shapes:new Set()};info.minN=Math.min(info.minN,n);info.minHi=Math.min(info.minHi,hi);info.minMarked=Math.min(info.minMarked,marked);info.profiles.add([n,hi,marked].join(','));info.shapes.add(A.join(',')); if(k===4&&Number(key.split(',')[1]).toString(2).replaceAll('0','').length===1){info.detail??=new Set();info.detail.add(A.join(',')+'|'+p.join(',')+'|'+deg.join(','));}witnesses.set(key,info);
    }
   }
  }
 }
 return {graphs,signs,hits:[...hits],witnesses:[...witnesses].map(([k,v])=>[k,{...v,profiles:[...v.profiles],shapes:v.shapes.size,detail:v.detail?[...v.detail]:[]}]),rows:R.filter(r=>hits.has([r.k,r.bad].join(","))).length};
}

let R=sourceRows(),a=scan(graphs(3),R),b=scan(graphs(4),R);
console.log(a.graphs,a.signs,a.rows,b.graphs,b.signs,b.rows);
if(a.graphs!==314||a.signs!==84441||a.rows!==296||b.graphs!==520||b.signs!==462585||b.rows!==352)throw Error("census");
let V=new Map(b.witnesses),C=new Map(a.witnesses),rows={};
for(let r of R){let s=r.bad.toString(2).replaceAll("0","").length,key=[r.k,s].join(",");let q=rows[key]??={count:0,minN:99,minHi:99,minMarked:99,subcubic:0};q.count++;let v=V.get([r.k,r.bad].join(","));q.minN=Math.min(q.minN,v.minN);q.minHi=Math.min(q.minHi,v.minHi);q.minMarked=Math.min(q.minMarked,v.minMarked);q.subcubic+=C.has([r.k,r.bad].join(","))}
console.log(rows,V.get("4,1024").detail);
```

## Archive crossings
* [Four-color four-port invisible trades](https://github.com/eliottcassidy2000/math/commit/9376f1cfad825debf435fc1761bee5cf18483b37): pair marginals miss six distinct characters, illustrating why the full four-bit word and mark order are kept.
* [Moore-57 four-edge unique completion](https://github.com/eliottcassidy2000/math/commit/2c5e646f26d57ace1738e4fd3251671d1e07e31b): actual private neighbors and missing-partner degree budget reconstruct a sparse boundary; here exact saturation of the nine-neighbor fresh star is the key physical restriction.
* [Two-rail spoke saturation, exact degree-two threshold](https://github.com/eliottcassidy2000/math/commit/9948029b117a27c4a28a4c9782a5ad03b55ae2b2): the two endpoint lists cannot be pooled before charging individual incidences. Here the high-site count alone is insufficient; one high marked spoke and one unmarked four-page spoke have distinct duties.

The unrestricted order-nine selector and Erdős #151 remain open. The main novelty is complete degree-seven and degree-eight exclusion for the receiver when the indicated port count is large, and the exact recursive return at four-port singletons.
