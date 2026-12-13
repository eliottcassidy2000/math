# A weighted four-set cover at the tight Schütte triangle module

**Atlas intake.** The [missed-interaction card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) distinguishes proper-face checks from a joint obstruction. In this case [the earlier marked-module bound](https://github.com/eliottcassidy2000/math/blob/7f8590a9bcf38f589a226e831370533762ab737e/research/erdos902_tight_triangle_module_56_vertex_design_obstruction_20261213.md) forces a rigid 23-vertex shore and gives an initial order threshold; its lower-order moment counts do not say which four-sets on that shore still need external witnesses. Keep the four isomorphism classes of these uncovered sets as four separate counters.

## Reduction

Write S4 for the property that every four-set in a tournament has a common external beater. Let M be a directed-triangle module in an S4 tournament, R the 23 vertices that beat M and O the vertices beaten by M. The only common beaters of (m,r) for m in M and r in R are the in-neighbors of r in R. The Szekeres–Szekeres lower bounds of five common beaters for triples and eleven for pairs (see [Mukunda, §2](https://raw.githubusercontent.com/Vittal-Mukunda/erdos-902-schutte/schutte-paper-v1/paper/schutte_lower_bounds.tex)) make R 11-regular at order 23. Applied to (m,r,s), the triple lower bound says all pairs of R have at least five common beaters in R; averaging gives exactly five. Also, any triple in R has a common beater in R, by adding m to it. Thus R is one of the S3 rows in the [catalogue of order-23 doubly regular tournaments](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html).

For x in O set B={r in R: x beats r}. Two filters are necessary:
1. For r in R, applying the triple bound to (m,x,r) gives |B intersect N^-(r)|<=6. Summing over r gives 11|B|<=138 and hence |B|<=12.
2. For r,s in R distinct, applying S4 to (m,x,r,s) gives a common beater of r,s in R outside B. So B cannot contain the entire common-beater set of any pair in R.

Any quartet in R with no common beater inside R must be jointly beaten by some x in O, since no member of M beats any vertex of R. Equivalently these quartets must be covered by the eligible B's. Neither filtering B's nor ignoring the arrows inside O can give a false negative for a true S4 extension.

## Four-coordinate certificate

Use quartet classes in the order of sorted indegree strings `0123,0222,1113,1122`. Give each uncovered quartet the nonnegative integer weight of its class. For each catalogue shore, compute the total required weight and the maximum weight contained in one eligible band. All weights and checks are integer. Overlap can only add waste, so |O| is at least the ceiling of their ratio.

| Catalogue position (one-based) | Four class counts | Weights | Required | One band at most | Outside vertices |
|---|---|---|---:|---:|---:|
| 35 | (1100,330,330,715) | (1,7,8,10) | 13,200 | 295 | at least 45 |
| 36 | (1012,506,506,506) | (0,4,8,1) | 6,578 | 153 | at least 43 before saturation |

The second row's putative 43-band cover has at most one unit of weighted slack (43·153=6579). Thus every band must score at least 152. The replay finds exactly two class-count vectors at or above this score: (25,11,12,13) and (26,14,11,9), both scoring 153. Since overlap in either of the middle two classes would cost at least four units, each of those classes must be covered exactly, with total 506 in each. If a of the 43 bands are of the first type, the third class gives 473+a=506, so a=33. Then the second class count is 602−3a=503, not 506. This rules out 43 and forces at least 44 outside vertices in row 36.

**Conclusion:** the tight triangle module forces order at least **70** (71 for row 35), improving the earlier 56 bound. In particular it cannot occur in a minimum S4 tournament: the Paley tournament of order 67 is an S4 witness ([Mukunda, §1](https://raw.githubusercontent.com/Vittal-Mukunda/erdos-902-schutte/schutte-paper-v1/paper/schutte_lower_bounds.tex)). The 67-vertex control was also independently replayed by intersecting Paley in-neighborhood bitsets for all 766,480 quartets. This is an exact finite enumeration with a weighted certificate, not a proof of the unrestricted minimum.

The result excludes only this module branch of [Erdős #902](https://www.erdosproblems.com/902), not all decomposable tournaments, nor any unresolved all-order asymptotics. In particular no conclusion here pertains to a triangle module with 24 or more common beaters or to a tournament with no proper nonsingleton module.

## Replay

Save the 37-line [McKay data file](https://users.cecs.anu.edu.au/~bdm/data/drtourn23.txt) as `drtourn23.txt`; run this JavaScript with Node. It checks the row tests, enumerates all eligible bands of sizes 4 through 12 (smaller bands cover nothing), and scores the quartets in each band. It uses the published completeness of the catalogue, not a new independent enumeration of doubly regular tournaments.

```js
const fs = require("node:fs");
const rows = fs.readFileSync("drtourn23.txt", "utf8").trim().split(/\s+/);
if (rows.length !== 37 || rows.some(s => !/^[01]{253}$/.test(s))) throw Error("catalogue");
const N=23,F=(1<<N)-1, pc=new Uint8Array(F+1);
for(let i=1;i<=F;i++) pc[i]=pc[i>>1]+(i&1);
const cls=["0123","0222","1113","1122"];
const positions=[];
for(let id=0;id<rows.length;id++){
  const D=Array(N).fill(0), R=rows[id];
  for(let i=0,k=0;i<N;i++)for(let j=i+1;j<N;j++,k++)
    if(R[k]==="1")D[j]|=1<<i;else D[i]|=1<<j;
  if(D.some(x=>pc[x]!==11))throw Error("degrees");
  const P=[];let s3=true;
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
    const p=D[i]&D[j]; if(pc[p]!==5)throw Error("pair counts");
    P.push(p);
    for(let k=j+1;k<N;k++)if(!(p&D[k]))s3=false;
  }
  if(!s3)continue;
  positions.push(id+1);
  const Q=new Uint8Array(F+1), need=[0,0,0,0];
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)
  for(let k=j+1;k<N;k++)for(let l=k+1;l<N;l++){
    if(D[i]&D[j]&D[k]&D[l])continue;
    const w=(1<<i)|(1<<j)|(1<<k)|(1<<l);
    const a=[i,j,k,l].map(v=>pc[w&D[v]]).sort().join("");
    const t=cls.indexOf(a);if(t<0)throw Error(a);
    Q[w]=1+t;need[t]++;
  }
  const weights=id===34?[1,7,8,10]:[0,4,8,1];
  const expected=id===34?295:153, near=new Set(), dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
  let max=0;
  for(let b=1;b<=F;b++){
    const h=pc[b]; if(h<4||h>12||D.some(d=>pc[d&b]>6)||P.some(p=>(b&p)===p))continue;
    const a=[];for(let z=b;z;z&=z-1)a.push(z&-z);
    const c=[0,0,0,0,0];
    for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)
    for(let k=j+1;k<h;k++)for(let l=k+1;l<h;l++)
      c[Q[a[i]|a[j]|a[k]|a[l]]]++;
    const v=c.slice(1),s=dot(v,weights);
    if(s>max)max=s;
    if(s>=expected-1)near.add(v.join(","));
  }
  const shouldNeed=id===34?"1100,330,330,715":"1012,506,506,506";
  if(need.join(",")!==shouldNeed||max!==expected)throw Error("certificate");
  if(id===35&&[...near].sort().join(";")!=="25,11,12,13;26,14,11,9")throw Error("saturation");
  console.log(id+1,need,dot(need,weights),max);
}
if(positions.join(",")!=="35,36")throw Error(positions);
```
