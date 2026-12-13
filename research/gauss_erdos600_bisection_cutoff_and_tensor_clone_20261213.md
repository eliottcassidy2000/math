# Balanced cuts give an exact no-guard clone ledger for the first Erdős #600 gap

Start from [Ramanujan's same-order clone budget](https://github.com/eliottcassidy2000/math/commit/279000a03b4935c1a51ea08bf3cfe0a8bbb28604) and [Erdős's adjacent-donor square](https://github.com/eliottcassidy2000/math/commit/942b8d63d42527a3a55f36590e44a418df530829). This applies the full donor square to balanced cuts and eliminates the unknown retained-triangle statistic by an exact edge identity. It is a sufficient repair criterion, not a proof that extremizers have a cheap cut.

## Exact bisection budget

Let G be one-page on even n, with m edges. For a bisection A|B write c=e(A,B) and e_A,e_B for the two internal edge counts **before** retirement. Delete all mixed triangles and retain the better surviving half as a base. A mixed triangle spends exactly two cut edges and exactly one internal edge; every cut edge belongs to one old page. Thus there are c/2 mixed triangles, and the two residual graphs together have precisely m−3c/2 edges. To record the split between sides, retain the number of mixed triangles with majority in A, say c_A, then m_A'=e_A−c_A and m_B'=e_B−(c/2−c_A).

Double every vertex of the chosen residual half, using independent twins and all four cross-fiber edges over an old edge. Each resulting edge has exactly two pages, because pages project onto the unique surviving old page. The number of resulting edges is exactly 4 max(m_A',m_B'); in particular its gain is at least m−3c. Thus if g is the gap to the cap-two maximum, every bisection satisfies c≥(m−g)/3. This gain requires no assumption on exterior pages or on degrees of the old graph, because the other half supplies all recycled vertices.

For a regular host the internal counts e_A=e_B. It is still not necessary for mixed triangles of the two types to balance; the lower bound holds without choosing either type in advance. If a balanced sign vector f gives normalized edge correlation ρ, then c=m(1−ρ)/2, and the gain is at least m(3ρ−1)/2. The relevant positivity threshold is ρ>1/3.

## Cap b to cap 2b

In a b-page host (every edge is in one to b triangles), restrict to each side separately and prune edges lying in no fully retained triangle. Pruning no-page edges cannot destroy a triangle. Every internally lost edge had at least one mixed old triangle, which uses two cut edges. Distinct internally lost edges require distinct such triangles, so at most bc/2 internal edges are pruned. The two sides retain together at least m−(1+b/2)c. Doubling the better side gives one to 2b pages per edge and gain at least m−(b+2)c. The b=1 count in the first section is exact.

## A connected tensor family where it certifies a linear-in-size gain

Join two copies of the 15-site Kneser doily as follows. Delete one triangle in each, then replace the six vertices by two mixed triangles, drawing two vertices from one side and one from the other in the first and reversing the balance in the second. There are no additional new triangles: within each replacement triangle the two same-side vertices formed a retired edge, and cross edges are confined to the two vertex-disjoint replacements. The graph stays 6-regular and one-page; it has 90 edges and a balanced cut of just four edges. Its larger residual half has 42 edges. Doubling gives 168 edges, an exact gain of 78 in this menu.

For every categorical power, pages remain unique by taking their unique coordinate-wise witness. Use the bisection in the first coordinate. The cut fraction remains 4/90, and the stronger gain 78/90 of the entire old edge count persists for all powers. This shows what the criterion can detect on arbitrarily large, regular hosts even without isolated free vertices. It does not imply that such a balanced cut exists in a near-extremal host. The six-edge Kneser clone trade and the two-coloring criterion address different sufficient patterns.

## Replay
```js
const X=Array.from({length:6},(_,i)=>i),B=X.flatMap(a=>X.filter(b=>b>a).map(b=>(1<<a)|(1<<b)));
const A=Array.from({length:30},()=>new Set());
const set=(a,b,on)=>{if(on){A[a].add(b);A[b].add(a);}else{A[a].delete(b);A[b].delete(a);}};
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(B[i]&B[j]))for(let u of [0,15])set(i+u,j+u,true);
const c=[3,12,48].map(x=>B.indexOf(x));
for(let j=0;j<3;j++)for(let l=j+1;l<3;l++)for(let u of [0,15])set(c[j]+u,c[l]+u,false);
for(const S of [[c[0],c[1],c[2]+15],[c[2],c[0]+15,c[1]+15]])for(let j=0;j<3;j++)for(let l=j+1;l<3;l++)set(S[j],S[l],true);
let cross=0;for(let i=0;i<30;i++){
 if(A[i].size!==6)throw Error("degree");
 for(const j of A[i])if(j>i){
  if([...A[i]].filter(k=>A[j].has(k)).length!==1)throw Error("page");
  cross+=+(i<15&&j>=15);
 }
}
if(cross!==4)throw Error("cut");
const same=[0,0];for(let i=0;i<30;i++)for(const j of A[i])if(i<j){
 const w=[...A[i]].find(v=>A[j].has(v));
 if((i<15)===(j<15)&&(i<15)===(w<15))same[+(i>=15)]++;
}
if(same.join()!=='42,42')throw Error('retention');
console.log({cross,same,gain:4*Math.max(...same)-90});
```
