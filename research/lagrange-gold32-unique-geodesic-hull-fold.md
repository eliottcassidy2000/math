# Gold32: the unique fold of the all-geodesic hull

The [4/2/2 bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) is isometric. Its **ambient all-geodesic hull** is larger, but it has a **unique distance-nonincreasing retraction** onto that register.

Name the six core labels a,b,c,d,e,f = 340,782,1564,543,603,1865. The 42-order register G consists of the 36 orders [abc][def] plus adcb[ef], dacb[ef], acdb[ef]. Brackets permit all internal orders. Let H consist of orders where each of a,b,c precedes both e,f. Relative to the order of a,b,c, d either occurs in one of the three slots before the last of those letters (two tail orders each), or is in the final three-letter block (six orders). Thus H has 6(3·2+6)=72 orders.

Each adjacent swap flips one named tournament comparison. Ambient distance is the number of differing comparisons, by adjacent inversion sorting. The two optimal words dacbef and bcafed agree exactly on the six comparisons defining H. No shortest route can change those comparisons. Conversely any word that agrees on those six lies on a shortest route between them, since its comparison vector adds no excess Hamming distance. The six halfspaces are themselves geodesically convex, so this one interval is the entire convex hull of the optimum register. It strictly contains G. For this pair there are 471 ambient shortest routes but only 140 stay inside G.

## Unique fold

Initialize the image domain to the singleton {x} on G and all of G elsewhere in H. For each directed edge x–y of H, discard a candidate image of x that has no candidate image of y at distance at most one. No retraction is lost. The replay below shows all 30 remaining domains become singleton and the resulting assignment satisfies every edge constraint. Thus this is an existence and uniqueness certificate, with no branching. An edge can contract to a vertex. Since H is convex and G is isometric, the edge condition gives the metric assertion for every pair. Every shortest path in H between two fixed register orders projects to an equally long shortest path in G, without contracted edges on that path: otherwise the image would beat their true distance.

For starts 57 and 56 the core hull and fold are identical (the terminal singleton is inert). Start 55 has an independent tail edge, so its hull has 144 orders and retracts onto the 84-order register. The fold is still unique: each fixed-tail copy of H is the interval between the same optimal pair in that tail layer. A retraction cannot change the tail on this interval: there is no spare step for changing and then restoring it. Core uniqueness applies on each slice.

This extends [atlas card A06, coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). Preserving distances, preserving the full family of geodesics, and projecting those geodesics are different properties. It is also a different closure from [comparison-wise majority](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md), which adds cyclic tournaments, not additional linear orders. The fold applies to these named Gold32 schedules, not arbitrary elliptic curves or global BSD.

```js
const words=s=>s.length<2?[s]:[...s].flatMap(x=>words(s.replace(x,"")).map(y=>x+y));
const H=words("abcdef").filter(x=>[..."abc"].every(a=>[..."ef"].every(b=>x.indexOf(a)<x.indexOf(b))));
const G=new Set([...words("abc").flatMap(x=>words("def").map(y=>x+y)),
                   ...["adcb","dacb","acdb"].flatMap(x=>words("ef").map(y=>x+y))]);
const d=(x,y)=>{let n=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)n+=y.indexOf(x[i])>y.indexOf(x[j]);return n};
const E=H.flatMap((x,i)=>H.flatMap((y,j)=>d(x,y)===1?[[i,j]]:[]));
const D=H.map(x=>G.has(x)?[x]:[...G]);
let change=true;
while(change){change=false;for(const [i,j] of E){
  const s=D[i].filter(x=>D[j].some(y=>d(x,y)<=1));
  if(s.length!==D[i].length){D[i]=s;change=true;}
}}
const u="dacbef",v="bcafed";
function paths(bank) {
  const ordered=[...bank].sort((a,b)=>d(a,v)-d(b,v)),Q=new Map([[v,1]]);
  for(const x of ordered.slice(1)) Q.set(x,ordered.reduce((t,y)=>t+(d(x,y)===1&&d(y,v)+1===d(x,v)?Q.get(y):0),0));
  return Q.get(u);
}
if(H.length!==72||G.size!==42||!H.every(x=>d(u,x)+d(x,v)===d(u,v))||
   D.some(s=>s.length!==1)||E.some(([i,j])=>d(D[i][0],D[j][0])>1)||
   paths(H)!==471||paths(G)!==140) throw Error("Gold32 fold");
```
