# Four simultaneous phase changes connect the cap-seven guards

On the [96 cap-seven adjacency guards through prime 37](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md), draw an edge when two valid CRT phases differ at most k named primes. Fermat's [cap-eleven parent lock](https://github.com/eliottcassidy2000/math/blob/6bd0b3ccb6bb86952bc1165cf1b2b27e0ac95b2d/research/fermat-gilbreath-cap-eleven-adjacency-guard-parent-lock.js) asks whether vertices can mix. On cap seven the full graph, rather than one selected parental pair, has sharp connectivity threshold **k=4**:

- One-prime changes: 96 isolated vertices.
- Up to two primes: 13 components, of sizes 26, 20, 19, 7, 5, 5, 4, 2, 2, 2, 2, 1, 1.
- Up to three primes: two components, of sizes 87 and 9.
- Up to four primes: all 96 connected.

The one-prime obstruction is general. Suppose two full guards differ at one prime p. Any hole not already covered by their common rows must lie in both of the distinct residue rows at p, which is impossible. Therefore the common rows alone cover all holes. Whenever every prime of the guard is necessary, no one-prime move can exist. This applies directly to the cap-seven guards because the prior minimum-cover certificate requires all eleven available odd primes. The higher-component sizes below are a finite exact computation, not a claim about cap eleven or about real prime starts.

Run the JavaScript block of the [guard census](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md), followed in the same file by:

~~~js
const D=[...phases.values()].map(s=>s.map(([,a])=>a));
const d=(a,b)=>a.filter((v,j)=>v!==b[j]).length;
const hist=Array(10).fill(0);
for(let i=0;i<D.length;i++)for(let j=0;j<i;j++)hist[d(D[i],D[j])]++;
if(hist.join()!=="0,0,117,155,289,460,669,903,1152,815")throw Error("distances");
function components(k){
 const seen=new Set(),result=[];
 for(let i=0;i<D.length;i++)if(!seen.has(i)){
   const q=[i];seen.add(i);
   for(let t=0;t<q.length;t++)for(let j=0;j<D.length;j++)
     if(!seen.has(j)&&d(D[q[t]],D[j])<=k){seen.add(j);q.push(j);}
   result.push(q.length);
 }
 return result.sort((a,b)=>b-a).join(",");
}
if(components(2)!=="26,20,19,7,5,5,4,2,2,2,2,1,1"||components(3)!=="87,9"||components(4)!=="96")throw Error("components");
console.log(hist,components(2),components(3),components(4));
~~~
