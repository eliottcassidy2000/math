# Erdős 151: exact nine-site frozen-link obstruction atlas and movable edge banks

Extends [Kaczynski's exact eight-site theorem](https://github.com/eliottcassidy2000/math/blob/1186e9a61ce60e197dca8d37cc3e67b09e97fa7a/research/kaczynski-erdos151-degree-eight-universal-extension-and-four-page-cycles.md). A frozen link is a triangle-free graph L with edge colors c(uv). Extension means choosing bits b(v) such that no link edge has b(u)=b(v)=c(uv). Universally extensible means this is possible for every signing.

## Exact results (exhaustive, reproducible)

There are 1,897 unlabelled triangle-free graphs on nine vertices. Exactly 86 are hostile to at least one frozen signing; all 86 have edge bipartization number exactly 2, and all others have at most 1. The hostile histogram by number of edges 10 through 16 is 4,12,28,23,14,4,1. Exactly SIX edge-minimal hostile cores, allowing isolated padding, exist at this order. Three are the eight-site cores, and three are genuinely new connected nine-site cores.

Core descriptions (path lengths; unspecified K4 edges have length 1):
- Four parallel paths between two hubs, lengths 2,2,3,3, plus isolated site: 10 edges, 4 hostile edge signings.
- K4 with a 4-cycle subdivided once: 10 edges, 6 hostile signings.
- K4 with two opposite edges subdivided to length 3: 10 edges, 6 hostile signings.
- Two C5's sharing exactly one vertex: 10 edges, 2 hostile signings.
- K4 with one edge length 3 and three edges length 2, specifically edges 01,02 length 1; 03,13,23 length 2; 12 length 3: 11 edges, 6 hostile signings.
- Triangle of three branch hubs with double paths along each side: lengths (2,2), (2,2), (1,3). 12 edges, 8 hostile signings.

These are subgraph obstructions, not induced obstructions. Adding fixed-signed edges cannot restore satisfiability, since hostile signing remains on the subgraph. Conversely any finite hostile graph contains an edge-minimal hostile subgraph. Thus six cores give the exact test for any graph on <=9 sites, not just tested signings.

## Movable bank interpretation

If S is a set of physical link edges whose colors can be chosen freely after the other colors are frozen, then every frozen input extends iff L-S is universally extensible. Necessity follows from any hostile signing on the retained edges; sufficiency follows by satisfying those edges, then choosing each free edge color to avoid the two endpoint bits. Equivalently S is a transversal of the six minimal cores. This makes the link extension problem a named deletion bank, not a Hamming-distance heuristic. Since any hostile nine-site link has <=16 edges and each core has >=10, any seven freely recolorable link edges suffice. On eight sites, seven hostile isomorphism classes have at most 12 edges and all minimal cores have 10; three arbitrary free edges suffice.

For the eight-site hostile classes, direct signing enumeration also gives:
degrees sorted / edges | bad signings | min one-flip repair count | number of fixed universal single repair edges | largest all-bad coordinate subcube dimension
22222244 /10 | 4 |10 |10 |0
22223344 /11 |12 |10 |10 |1
22333344 /12 |48 |9 |8 |2
22223333 /10 (both types) |6 each |10 |10 |0
22333333 /11 |24 |9 |8 |1
33333333 /12 |78 |8 |8 |2

All exceptional non-universal single repair directions join two degree-three sites. In the two classes with dimension-two all-bad coordinate subcubes, the two free directions are disjoint edges (there are respectively two and six possible unordered pairs). Thus any two free edges sharing an endpoint suffice, as does one free edge incident to a link vertex of degree other than 3. This concerns the actual ability to recolor a link edge, e.g. a link edge in no triangle of the already-colored host G-v. It is not an unrestricted 8- or 9-degenerate theorem.

## Standalone exhaustive proof

The canonical key uses iterative color refinement followed by permutations within final color classes. For fixed order, final color IDs are canonical because refinement sorts the exact color-neighborhood tags; two isomorphic graphs have identical key, and equality of the least packed adjacency word exhibits an isomorphism. The enumeration appends every independent neighborhood to each previous representative, so induction covers every triangle-free graph once. The signing test marks all assignments compatible with any chosen vertex bit vector, explicitly enumerating submasks on edges with unequal endpoints. Edge-minimal roots are checked by deleting each individual edge. A connected component with at most one bad cut edge can always extend by complementing its cut to fix the one same-shore edge; for <=9 triangle-free vertices two components cannot both contain an odd cycle. Therefore optimizations that skip cut-defect <=1 graphs are exact.

```js
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}
function badsign(A){let E=edges(A),l=1<<E.length,covered=new Uint8Array(l),remaining=l;
 for(let b=0;b<(1<<A.length);b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){if(!covered[fixed|s]){covered[fixed|s]=1;remaining--}if(!s)break}if(!remaining)break}
 return {remaining,covered}}
let L=[[]];
for(let n=0;n<9;n++){let M=new Map;for(let A of L)for(let s=0;s<1<<n;s++){if(A.some((a,i)=>(s>>i&1)&&(a&s)))continue;let B=A.map((a,i)=>a|((s>>i&1)<<n)).concat(s),key=canon(B);if(!M.has(key))M.set(key,B)}L=[...M.values()];console.log(n+1,L.length);
 if(n===7||n===8){let H=[],hist={};for(let A of L){let d=cutdef(A);if(d<=1)continue;let b=badsign(A);if(!b.remaining)throw Error("unexpected universal");let m=edges(A).length;hist[m]=(hist[m]||0)+1;H.push({A,d,m,b:b.remaining});
 if(n===7){let E=edges(A),B=b.covered,l=B.length,common=l-1,min=Infinity,max=0,dirs=new Set();for(let x=0;x<l;x++)if(!B[x]){let cand=0;for(let i=0;i<E.length;i++)if(!B[x^(1<<i)])cand|=1<<i;common&=~cand;min=Math.min(min,E.length-pop(cand));for(let s=cand;;s=(s-1)&cand){let ok=true;for(let r=s;;r=(r-1)&s){if(B[x^r]){ok=false;break}if(!r)break}if(ok){let q=pop(s);if(q>max){max=q;dirs=new Set()}if(q===max)dirs.add(s)}if(!s)break}}
 console.log({E,b:b.remaining,min,common:pop(common),exceptional:E.filter((_,i)=>!(common>>i&1)),max,dirs:[...dirs].map(s=>E.filter((_,i)=>s>>i&1))})}}
 let minimal=[];for(let c of H){let ok=true;for(let [i,j] of edges(c.A)){let B=c.A.slice();B[i]^=1<<j;B[j]^=1<<i;if(cutdef(B)>1&&badsign(B).remaining){ok=false;break}}if(ok)minimal.push(c)}console.log({hist,minimal})}
}
```

Scope: exact finite local extension classification and new sufficient movable-bank rules; general Erdős 151 remains open.
