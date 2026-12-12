# Two Gold-graph insertions have an exact matching deletion law

Extend [Hadamard's single-insertion obstruction](https://github.com/eliottcassidy2000/math/blob/582c94c907777d1a9dc4e5160ce2fec98f385aeb/05-knowledge/results/hadamard_balanced22_puncture_and_gold_trade_obstructions_20261212.md). For the 32-site binary Gold graph (x,x³) over F32, adding two specified outside points requires between **five and nine** deletions, depending on the pair. Up to fixing the first outside point, the exact frequencies over the 991 available second points are:
```
deletions  5    6    7    8   9
pairs     110  436  315  120  10
```
This is about repairs of the particular Gold seed, not the existence of a 33-site Sidon configuration or a 32-probe factor-vote code.

## General matching reduction

In any binary Sidon seed, for an outside point x the triples of old sites summing to x are pairwise disjoint: if two triples share one site, subtract it and obtain two distinct pairs with the same sum (two shared sites already force equality). Thus for two outside points x,y take the two disjoint families A,B and form the bipartite graph on their triples with an edge whenever two triples intersect. The least old deletion count hitting all triples of the two families is |A|+|B|−nu where nu is the maximum matching size. A matching chooses one deletion at each coupled pair and one per remaining triple. Conversely assign each triple one of its deleted vertices; a deletion assigned to two triples gives a matching edge, and all other deletions pay for at most one assigned triple.

There is at most one pair {u,v} of old sites summing to x+y, by Sidon. If it exists, at least one of u,v must also be deleted. Compute the matching formula separately after forcing deletion of u and of v, removing the triples that choice already hits, and add one. Take the smaller count. These are all possible four-distinct obstructions after two insertions; the method is exact, not a test limited to one-step repairs.

For the cubic graph the affine shear from the single-insertion proof moves the first outside point to (0,w) with w≠0. Multiplication of the graph coordinates by a and a³ then moves w to 1 since cubing is bijective on F32. Thus one fixed first point suffices without losing any pair. Every outside point has five triples by the old theorem. The replay performs exact matching computations and checks the finite answer: a requirement from the old pair increases the deletion budget by one in 391 of the 991 normalized pairs, while in the other 600 it adds nothing. In particular five deletions suffice for both insertions only for the listed 110 relative positions.

```js

const q=32,P=37;
function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&q)a^=P}return x;}
const G=Array.from({length:q},(_,i)=>(i<<5)|mul(i,mul(i,i)));
const H=Array.from({length:q*q},()=>[]),Pair=new Map();
for(let i=0;i<q;i++)for(let j=0;j<i;j++){
 Pair.set(G[i]^G[j],[(1<<i),(1<<j)]);
 for(let k=0;k<j;k++)H[G[i]^G[j]^G[k]].push((1<<i)|(1<<j)|(1<<k));
}
function mm(A,B){let n=0,m=Array(B.length).fill(-1);
 function aug(i,seen){for(let j=0;j<B.length;j++)if((A[i]&B[j])&&!seen[j]){seen[j]=1;if(m[j]<0||aug(m[j],seen)){m[j]=i;return true;}}return false;}
 for(let i=0;i<A.length;i++)if(aug(i,[]))n++;return n;}
const stats={},split={},samples={};
for(let v=1;v<q*q;v++)if(v!==1&&!G.includes(v)){
 const A=H[1],B=H[v],d=Pair.get(v^1);
 const only=A.length+B.length-mm(A,B);
 let k=only;
 if(d)k=Math.min(...d.map(u=>{const X=A.filter(a=>!(u&a)),Y=B.filter(b=>!(u&b));return 1+X.length+Y.length-mm(X,Y)}));
 stats[k]=(stats[k]??0)+1;samples[k]=v;const x=[only,k,!!d];split[x]=(split[x]??0)+1;
}
console.log({stats,split,samples});
if(String([5,6,7,8,9].map(k=>stats[k]))!=="110,436,315,120,10")throw Error("census");
```
