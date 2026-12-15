# The complete unit-price three-primary bank has an exact linear-time optimum

The [specified-pair three-prime hardness](https://github.com/eliottcassidy2000/absolute-shtuka/blob/98370cbafdbf6e833658f711f0b621544256f811/sources/witt-unit-cost-three-primary-comparison-hardness.md) and independent [unit-price construction](https://github.com/eliottcassidy2000/math/blob/b3cf8369dc8b5827431253f5bccbf7fcc8a6f8a5/research/witt-clock-bundled-comparison-three-prime-unit-cost-hardness.md) leave open the geometry of a **complete** comparison menu. In the squarefree three-primary case it is easy, even though the allowed-pair restriction remains hard on bipartite graphs.

Let there be at most three nonempty primary supports A,B,C on n active charts. Each chart is in at least one. All chart-pairs are buyable at unit cost; an edge on the bank counts for a support iff both endpoints are in it. Let c be the number of connected components of the intersection graph of the nonempty supports. Define ε=1 if three supports are present, all three pairwise intersections are nonempty, and the triple intersection is empty. Define ε=0 otherwise. Then the exact bank size is
```
n - c + ε.
```

## Lower bound and constructions

Each connected cluster of intersecting supports must have its union connected by the bank, so n−c edges are necessary. In the exceptional case n−1 would make the bank a tree and the three connected induced supports would be three pairwise intersecting subtrees. These have a common vertex: choose a vertex in each pairwise intersection and take the median of the three in the ambient tree. The median lies on all three pair paths, and each path lies in its corresponding support. This contradicts the empty triple intersection.

If a cluster of supports has a common chart, use the star rooted there. This includes one or two intersecting supports and the three-support case with a common chart. If the support intersection graph on three supports is a path A–B–C, choose distinct x∈A∩B and y∈B∩C. Include x–y. Attach every other chart to a representative which carries all its labels: x for A-only and AB, y for C-only and BC, and either for B-only. This is a tree satisfying every support. Finally, in the exceptional case choose x∈A∩B, y∈B∩C and z∈C∩A. Buy their triangle; attach every other chart to one carrying all of its labels. Every support is connected and the count is n edges, as required.

Computing the seven squarefree membership classes and choosing their representatives takes O(n) time. The [marked comparison-cycle atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/comparison-graph-gcd-holonomy-and-vertical-torsion.md) and [junction-tree margin test](https://github.com/eliottcassidy2000/math/blob/8726f12905fddd49b3aa489d006a3ee5d0469ebf/research/bott-junction-tree-margins-sharp-noise-distance.md) retain distinct data; here the sole obstruction to a forest on three squarefree complete supports is a triangle of intersections with no common chart. Unequal digit budgets or higher prime powers introduce more than these three supports and are not covered.

## Exhaustive small replay

Brute force of every pair bank agrees for all 791 active type multisets through five charts.

```js
function testComplete(maxN=5){
 let checked=0;
 function expected(V){
  const G=[0,0,0], PS=[1,2,4], active=V.reduce((a,b)=>a|b,0);
  for(const v of V)for(let i=0;i<3;i++)if(v&PS[i])G[i]|=v;
  let comps=0,used=0;
  for(const p of PS)if((active&p)&&!(used&p)){
   comps++;let h=p;
   for(let i=0;i<3;i++) for(let j=0;j<3;j++)if(h&PS[j])h|=G[j];
   used|=h;
  }
  const bad=active===7&&!V.includes(7)&&[[1,2],[1,4],[2,4]].every(([a,b])=>V.some(v=>(v&(a|b))===(a|b)));
  return V.length-comps+Number(bad);
 }
 function brute(V){
  const E=[];for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++)if(V[a]&V[b])E.push([a,b]);
  let best=E.length;
  for(let s=0;s<(1<<E.length);s++){
   let d=0;
   for(let k=s;k;k&=k-1)d++;
   if(d>=best)continue;
   if([1,2,4].every(p=>{
    let seen=0, first=V.findIndex(v=>v&p);
    if(first<0)return true;
    seen=1<<first;
    for(let w=0;w<V.length;w++)for(let i=0;i<E.length;i++)if(s&(1<<i)){
      const [a,b]=E[i];if((V[a]&V[b]&p)&&((seen>>a&1)||(seen>>b&1)))seen|=(1<<a)|(1<<b);
    }
    return V.every((v,i)=>!(v&p)||(seen>>i&1));
   }))best=d;
  }
  return best;
 }
 function visit(V,minimum){
   if(V.length){if(expected(V)!==brute(V))throw Error(V);checked++;}
   if(V.length===maxN)return;
   for(let i=minimum;i<=7;i++)visit([...V,i],i);
 }
 visit([],1);return checked;
}
console.log(testComplete());
```
