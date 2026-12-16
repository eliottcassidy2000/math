# A six-rectangle obstruction to gluing edge-grid plaquette self-pairings

This answers the compatibility question from [the marked pairing reconstruction](https://github.com/eliottcassidy2000/math/blob/7c48bd8f4fa659cd0bff8ee3ef19a3af75861f15/research/moore57-edge-grid-discriminant-pairing-plaquette-recovery.md). The **self**-pairings alone name the number 0,1,2 of diagonal edges in each rectangle, but not which diagonal is used when the number is 1. There is an exact joint consistency test even before triangles and four-cycles are excluded. In particular line-by-line validity is not sufficient: an explicit table on a 56×56 grid passes every separate row-pair and column-pair matching test and fails on only six named rectangles. This is a synthetic rejection certificate, not an obstruction that every candidate must exhibit.

## A parity graph recovers exactly the orientable tables

Name rows and columns by linearly ordered sets. For a row pair i<j and column pair c<d, let t_(ij|cd) be its diagonal count. If t=0 or 2 both edge bits are fixed. If t=1, use x=1 for edge (i,c)–(j,d), and x=0 for (i,d)–(j,c).

For fixed rows i,j, the diagonal count table on the columns must describe a disjoint union of doubled edges and simple cycles: any column already touching a doubled edge must have no singles, and every other column must have exactly two singles. That is necessary and sufficient for this row pair alone, since orienting each cycle gives one outgoing and one incoming edge in the permutation. The identical test applies with columns held fixed and rows running. If a line test fails, reject immediately.

If they all pass, create one vertex of a parity graph for every single-diagonal rectangle. At each common endpoint of two singles in a line cycle, require one of the two to point in and the other to point out. This is an XOR equation x⊕y=0 or 1. For example at a column c on a fixed row pair, the outgoing contribution of a rectangle is x if c is the smaller of its two columns and 1−x if larger. Similarly use the smaller/larger row for a fixed column pair. Thus a constraint is 1 for equal endpoint ranks and 0 for different ranks.

The table is realizable with both matching conditions iff the XOR of the constraint signs around every cycle of this graph is zero. A spanning forest then determines all bits from one free bit per connected component. If there are s components, there are exactly 2^s matching-compatible grid graphs. This is also a lossless read for the missing directions. To test actual Moore completion, add the boundary vertices and edges and forbid every triangle and four-cycle: each forbidden cycle gives a clause in at most four component bits, since every proposed diagonal is either fixed or a literal. The resulting formula is exact: a resulting 57-regular graph on 3250 vertices without such cycles has the entire vertex set in each radius-two ball, by the Moore count.

## A certificate on six rectangles

On labels 0,1,2,3 color the six pairs by the three one-factors
```
A={01,23}, B={02,13}, C={03,12}.
```
Mark a rectangle single exactly when its row-pair color and column-pair color are different; mark the others empty. Every separate line is a four-cycle, so always admits a matching orientation. But the following closed chain of variables has constraint signs 1,1,1,0,1,1:
```
01|02 → 01|03 → 01|13 → 03|13 → 03|01 → 03|02 → 01|02 .
```
Their XOR is 1. This is an incompatibility of named reads, not an assertion about the spectrum alone.

Embed the test in the actual candidate size q=56 by using `(I,a)` and `(J,b)` coordinates on rows and columns, with I,J modulo 14 and a,b modulo 4. Start with the regular grid matchings joining (I,a,J,b) to (I+s,a+t,J+s,b+t) for every nonzero (s,t). For a fixed pair of outer row and column coordinates I,J, the 4×4 internal sector uses only s=0 and t≠0. Replace the diagonal count table on a single such sector by the impossible 4×4 table. Each affected row-pair or column-pair separately still admits an orientation: its altered internal four-cycle is on a disjoint group of four target sites and uses the same sites. The six-rectangle contradiction survives unchanged. This embeds at every grid size divisible by four.

## Hoffman–Singleton control

On the genuine degree-seven grid, checking all 175 edge roots finds no single-diagonal rectangle: all row matchings are involutions in this grid chart, so the self-pairing table already specifies every edge there. This is a finite control, not an assumption that a degree-57 graph would behave the same way.

```js
const P=(s,i,j)=>25*s+5*i+j, A=Array.from({length:50},()=>Array(50).fill(0));
function link(a,b){A[a][b]=A[b][a]=1;}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 link(P(0,i,j),P(0,i,(j+1)%5));link(P(1,i,j),P(1,i,(j+2)%5));
 for(let k=0;k<5;k++)link(P(0,i,j),P(1,k,(i*k+j)%5));
}
for(let u=0;u<50;u++)for(let v=0;v<50;v++){
 let c=0;for(let w=0;w<50;w++)c+=A[u][w]*A[w][v];
 if(c+A[u][v]!==1+(u===v?6:0))throw Error("Moore relation");
}
const stats={};
for(let u=0;u<50;u++)for(let v=u+1;v<50;v++)if(A[u][v]){
 const vs=Array.from({length:50},(_,i)=>i), I=vs.filter(x=>x!==v&&A[u][x]), J=vs.filter(x=>x!==u&&A[v][x]);
 const G=I.map(a=>J.map(b=>vs.find(x=>A[a][x]&&A[b][x]))), variables=[], groups=new Map();
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let c=0;c<6;c++)for(let d=c+1;d<6;d++){
 const legs=[[G[i][c],G[j][d]],[G[i][d],G[j][c]]];if(A[legs[0][0]][legs[0][1]]+A[legs[1][0]][legs[1][1]]!==1)continue;
 const k=variables.length;variables.push(legs);for(const key of [`r${i},${j},${c}`,`r${i},${j},${d}`,`c${c},${d},${i}`,`c${c},${d},${j}`]){if(!groups.has(key))groups.set(key,[]);groups.get(key).push(k);}
 }
 const parent=variables.map((_,i)=>i);function root(i){while(parent[i]!==i)i=parent[i];return i;}
 for(const s of groups.values()){if(s.length!==2)throw Error("cycle");parent[root(s[0])]=root(s[1]);}
 const C=new Map;variables.forEach((v,i)=>{const t=root(i);if(!C.has(t))C.set(t,[]);C.get(t).push(v);});const Cs=[...C.values()];let possible=0;
 for(let mask=0;mask<(1<<Cs.length);mask++){
  const B=A.map(r=>r.slice());Cs.forEach((s,i)=>{if(mask>>i&1)for(const legs of s)for(const [u,v] of legs){B[u][v]^=1;B[v][u]^=1;}});
  let ok=true;for(let u=0;u<50&&ok;u++)for(let v=u+1;v<50&&ok;v++){let c=0;for(let w=0;w<50;w++)c+=B[u][w]*B[v][w];if(c+B[u][v]!==1)ok=false;}if(ok)possible++;
 }
 const stat=Cs.map(x=>x.length).sort((a,b)=>a-b).join(",")+" -> "+possible;
 stats[stat]=(stats[stat]??0)+1;
}
if(JSON.stringify(stats)!==JSON.stringify({" -> 1":175}))throw Error("Hoffman–Singleton control");
```
