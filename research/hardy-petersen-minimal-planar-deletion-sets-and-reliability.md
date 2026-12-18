# All minimal Petersen planar repairs, and their exact reliability

The [two-edge classification](https://github.com/eliottcassidy2000/math/blob/3b0bf3d3c0dbc64bdaf43dc922a4b0087e10ee9e/research/hardy-kuratowski-petersen-integral-planar-repair-threshold.md) and the [six-label line graph](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md) distinguish which pairs work. But a failed pair does not necessarily need to be replaced: a third deletion can give a planar graph even if **all three constituent pairs fail**.

**Exact result.** The inclusion-minimal planar deletion sets are the 60 successful pairs and five additional triples, one for each omitted label in the ordinary five-label Kneser model. Each triple leaves the full one-subdivision of K4 and has an explicit integral straight-line drawing. Every four-edge deletion works. Among the 455 three-edge choices exactly 445 work, so uniform three-edge deletion succeeds with probability **89/91**.

## Why only five genuinely new triples occur

Label the Petersen vertices by pairs from five symbols; an edge consists of disjoint pairs and has one omitted symbol. A failed two-edge deletion consists either of adjacent edges or of disjoint edges with the same omitted symbol. This is equivalent to the condition in the two-edge census: for two disjoint edges, no connector means the same omitted symbol.

Suppose three edges all fail pairwise. If they are all disjoint, they have the same omitted symbol e. These three edges are the three complementary-pair edges on the four remaining symbols. After deleting them there are four degree-three vertices, the pairs containing e. Each of the other six vertices connects exactly two of the four, and no two connect the same pair. The surviving graph is exactly the one-subdivision of K4.

Otherwise two of the edges share a vertex v. Their omitted symbols are different. If the third edge does not meet v, it cannot be incident to both other endpoints, since the latter share labels and so are nonadjacent. If it meets just one of them, that endpoint contains the *other* edge's omitted symbol, so the third edge cannot omit that symbol. It cannot fail both pair tests. Hence all three meet v. These are the ten star triples, and deleting a star isolates v and leaves the archived nonplanar Petersen-minus-v graph alongside it.

The successful-pair graph is L(K6), whose independent sets are matchings of K6 and therefore have size at most three. Thus every four-edge set contains a successful pair. Equivalently neither kind of pairwise-failing triple can be extended to a fourth. If edges are deleted independently with probability p, the exact failure polynomial is
```
(1−p)^15 + 15p(1−p)^14 + 45p²(1−p)^13 + 10p³(1−p)^12.
```

For an integral drawing of a new triple repair, use the K4 on (−60,0),(60,0),(0,25),(0,11) from the earlier note. Double all coordinates and subdivide each edge at its midpoint. Every resulting segment has integer length and the drawing is planar. This is an explicit marked repair, independent of the [general integral-drawing claim](https://hexagonmath.org/pdf/2612.03660v1).

## Replay

```js
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(!(V[i]&V[j]))E.push([i,j,31^(V[i]|V[j])]);
const bad=(e,f)=>e[0]===f[0]||e[0]===f[1]||e[1]===f[0]||e[1]===f[1]||e[2]===f[2];
let pair=0,star=0,omit=0,four=0;const P=[];
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){if(!bad(E[i],E[j]))pair++;
 for(let k=j+1;k<15;k++)if(bad(E[i],E[k])&&bad(E[j],E[k])&&bad(E[i],E[j])){
  P.push([i,j,k]);
  const L=[E[i],E[j],E[k]];
  if(L.every(e=>e[2]===L[0][2])){
   omit++;
   const I=[];for(let v=0;v<10;v++)if(V[v]&L[0][2])I.push(v);
   const remain=E.filter((_,z)=>![i,j,k].includes(z)),links=new Set;
   for(let v=0;v<10;v++)if(!I.includes(v)){
    const adj=remain.filter(e=>e[0]===v||e[1]===v).map(([a,b])=>a===v?b:a).sort((a,b)=>a-b);
    if(adj.length!==2||!adj.every(w=>I.includes(w)))throw Error("subdivision");
    links.add(adj.join());
   }
   if(links.size!==6)throw Error("the six K4 edges");
  }else if([L[0][0],L[0][1]].some(v=>L.every(e=>e[0]===v||e[1]===v)))star++;
  else throw Error("bad triple type");
 }}
for(const M of P)for(let j=0;j<15;j++)if(!M.includes(j)&&M.every(i=>bad(E[i],E[j])))four++;
if(pair!==60||star!==10||omit!==5||four!==0)throw Error("counts");
console.log({pair,star,omit,four});
```
