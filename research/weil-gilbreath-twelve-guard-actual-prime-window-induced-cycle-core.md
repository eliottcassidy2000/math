# The cap-144 guard is the unique longest rainbow induced cycle inside its actual prime window

Inside the interval [29327567641,29327568323], the [selected twelve-prime cap-144 tuple](https://github.com/eliottcassidy2000/math/blob/bed5f72c2012af8adcc724ccc9faea05662c19fc/research/littlewood-gilbreath-first-cap144-twelve-prime-tuple.md) lives among 36 consecutive primes, so it is not itself consecutive. Insert all the primes and use the **fixed ambient half-span 341** throughout: two vertices are adjacent iff their half-distance is a prime greater than 341/2. Under this observer the selected cap-144 cycle is the unique rainbow induced cycle of length 12 or more anywhere in the ambient graph. This is stronger than retaining it as a marked subset.

There are 31 edges. Stripping vertices of degree less than two removes 18 and then 3 sites, leaving the core
```
0,6,18,36,60,84,90,114,179,239,251,305,323,329,341
```
in half-slot coordinates. Any cycle remains in that core. Exhausting its 32,768 subsets gives:

| Sites in the induced cycle | All | Pairwise distinct guard labels |
|---:|---:|---:|
| 4 | 9 | 9 |
| 6 | 3 | 2 |
| 8 | 2 | 0 |
| 12 | 2 | 1 |

All other counts are zero. The three additional core sites outside the original cycle are 60, 90 and 239; none gives a second length-12 rainbow cycle. An independent chordless-path traversal on the unpeeled 36-site graph gives the same rainbow counts. Both computations keep the large-window threshold fixed even for cycles supported on shorter subintervals; changing the threshold with the subinterval is a different enumeration. Primality here is directly checked by trial division on the full actual interval, not assumed from a wheel.

This tests the [rooted observation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) distinction between local degrees and connected circuits, and [named seam labels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md) separately from topology. It is an actual-prime finite induced-subgraph census, not a consecutive 12-prime witness or a uniform Gilbreath run estimate.

## Independent subset replay

```js

function audit(){
 const x=29327567641,H=341;
 function prime(n){if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
 const P=Array.from({length:H+1},(_,i)=>i).filter(i=>prime(x+2*i));
 const edge=(a,b)=>{let d=Math.abs(a-b);return 2*d>H&&prime(d);};
 const edges=P.reduce((t,a)=>t+P.filter(b=>a<b&&edge(a,b)).length,0);
 let Q=P.slice(), peeling=[];
 for(;;){let next=Q.filter(a=>Q.filter(b=>edge(a,b)).length>=2);if(next.length===Q.length)break;
  peeling.push(Q.length-next.length);Q=next;
 }
 let census={},ordinary={},long=[];
 for(let m=1;m<1<<Q.length;m++){
  const V=Q.filter((_,j)=>m>>j&1);
  if(V.length<4||V.length%2)continue;
  const adj=V.map(a=>V.filter(b=>edge(a,b)));
  if(adj.some(a=>a.length!==2))continue;
  const seen=new Set([V[0]]),q=[V[0]];
  while(q.length)for(let y of adj[V.indexOf(q.pop())])if(!seen.has(y)){seen.add(y);q.push(y);}
  if(seen.size!==V.length)continue;
  ordinary[V.length]=(ordinary[V.length]??0)+1;
  const L=new Set(V.flatMap((a,i)=>adj[i].filter(b=>b>a).map(b=>b-a)));
  if(L.size!==V.length)continue;
  census[V.length]=(census[V.length]??0)+1;
  if(V.length>=12)long.push(V);
 }
 return {vertices:P.length,edges,peeling,Q,ordinary,census,long};
}
const r=audit();
const want={"vertices":36,"edges":31,"peeling":[18,3],"Q":[0,6,18,36,60,84,90,114,179,239,251,305,323,329,341],"ordinary":{"4":9,"6":3,"8":2,"12":2},"census":{"4":9,"6":2,"12":1},"long":[[0,6,18,36,84,114,179,251,305,323,329,341]]};
if(JSON.stringify(r)!==JSON.stringify(want))throw Error('census');
console.log(r);
```
