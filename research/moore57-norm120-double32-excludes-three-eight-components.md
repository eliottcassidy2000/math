# The 4+8+8+8 double-32 signature forces a disconnected 32-component

This removes another of [Euler's six single-32 class signatures](https://github.com/eliottcassidy2000/math/blob/ecfc53da4fffe093714765493e2545086c7070e1/research/moore57-norm120-single32-class-component-signatures.md), independently of the [4+12+12 exclusion](https://github.com/eliottcassidy2000/math/blob/997bcda54a450ef35a7138332c2daa17c0486a68/research/moore57-norm120-single32-excludes-4-12-12.md). It avoids searching the nine eight-sheet permutations of [the full double-32 reduction](https://github.com/eliottcassidy2000/math/blob/c9aac0085691c276a1c5bf193cf69b7a6f8ad16c/research/moore57-norm120-double32-pinned-permutation-block.md). Two of the smaller components already determine a footprint for the large one and force it to split as four components of order eight. This is conditional on the norm-120 chart.

## A shared eight-component supplies two complementary 2-factors

The claimed signature has deficiency component sizes 4+8+8+8+32 on each shore. The two tetrahedra contact only the respective opposite 32-components. Each source eight-component has row degree four into the opposite 32 (column degree one), and row degree zero into the opposite tetrahedron. Its three row degrees into the opposite eight-components sum to four. The component quotient squared norm forces their squares to sum to eight, so these degrees are 2,2,0. Each eight-component on either side receives two such blocks of degree two from the opposite eight-components: its other four incidences per vertex go to the opposite 32. The latter count also follows by the four named classes of the opposite tetrahedron, with one contact in each.

Fix a target eight-component B with deficiency adjacency R. Its two incident source eight-components have deficiency graphs A,A'. View the two degree-two incidence blocks as assigning a pair of B vertices to each source vertex. Each yields a simple 2-factor H,J on B: columns have degree two and no repeated pair is allowed. The two 2-factors are disjoint. The opposite 32 sends at most one contact to B per vertex, so it contributes no within-B common neighbor. The tetrahedron misses B entirely. Thus H∪J is exactly the graph complement of R (off the diagonal).

For H let N be the vertex-edge incidence, with rows on B. The adjacency intertwiner gives R N=N A. Therefore R commutes with N Nᵗ=2I+H, and A is constrained by endpoint multisets: the three A-neighbors of edge e=xy must be three edges of H whose combined endpoints are N_R(x) and N_R(y) as multisets. They must all be disjoint from e (otherwise their pair already shares a support neighbor). The same holds for J,A'. This local enumeration needs only the three possible 2-factor cycle partitions of eight: 8, 3+5, 4+4.

## The large footprint and its forced disconnection

Let C be the *target* 32-component. Its rows into the two source eight-components cover A and A' simultaneously: each C vertex has one neighbor in each, and the intertwiner makes both neighbor maps graph coverings. Label those respective neighbors by their edges e in H and f in J.

Every cross pair from the two source eight-components must share exactly one target support neighbor, since the components are distinct. Their only jointly used eight-component is B (their two zero positions are distinct by the column degree constraints). They both miss the target tetrahedron. Consequently a pair e,f is used at C **exactly when the two edges of B are disjoint**, in which case it is used once. There are 32 such ordered pairs, giving the full vertex set of the footprint without choosing any further incidence.

For a vertex (e,f), its potential three neighbors must project bijectively onto the three A-neighbors of e and the three A'-neighbors of f. Thus they are one of six matchings of a 3×3 list of possibilities, with entries allowed only when the resulting edges in B are disjoint. Require symmetry across vertices. The exact replay below leaves nine local presentations after imposing both small intertwiners. In every one of the nine there is a **unique** symmetric footprint adjacency, and its component sizes are **8,8,8,8**. In particular no connected C of order 32 is possible.

```js
function Ecycle(L){
 let E=[],a=0;for(const n of L){for(let j=0;j<n;j++){const x=a+j,y=a+(j+1)%n;E.push([Math.min(x,y),Math.max(x,y)]);}a+=n;}return E;
}
function graph(E){let A=Array.from({length:8},()=>[]);for(const[x,y]of E){A[x].push(y);A[y].push(x);}return A.map(r=>r.sort((a,b)=>a-b));}
function con(A){let V=new Set([0]);for(let q of V)for(let v of A[q])V.add(v);return V.size===A.length;}
function partner(A,E){
 const key=r=>[...r].sort((a,b)=>a-b).join();
 const D=E.map(([x,y])=>{
  const t=key([...A[x],...A[y]]),L=[];
  const P=E.map((e,i)=>e.every(z=>z!==x&&z!==y)?i:-1).filter(i=>i>=0);
  for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)for(let k=j+1;k<P.length;k++){
   const a=[P[i],P[j],P[k]];if(key(a.flatMap(s=>E[s]))===t)L.push(a.reduce((r,i)=>r|1<<i,0));
  }return L;});
 let O=[];
 function go(D){
  while(true){let ok=true;for(let i=0;i<8;i++){
   const L=D[i].filter(r=>D.every((p,j)=>i===j||p.some(s=>(r>>j&1)===(s>>i&1))));
   if(!L.length)return;if(L.length!==D[i].length){ok=false;D[i]=L;}
  }if(ok)break;}
  const i=D.findIndex(r=>r.length>1);
  if(i<0){const B=D.map(([r])=>Array.from({length:8},(_,j)=>j).filter(j=>r>>j&1));if(con(B))O.push(B);return;}
  for(const r of D[i])go(D.map((p,j)=>i===j?[r]:p));
 }go(D);
 return O;
}
const c3=A=>A.reduce((t,r,i)=>t+r.reduce((s,j)=>s+A[j].filter(v=>r.includes(v)).length,0),0)/6;
const c4=A=>A.reduce((t,r,i)=>t+A.slice(i+1).reduce((s,w)=>{const n=w.filter(z=>r.includes(z)).length;return s+n*(n-1)/2;},0),0)/2;
const typ=A=>c3(A)+","+c4(A);
function comb(P,k){
 if(!k)return [[]];let R=[];for(let j=0;j<=P.length-k;j++)for(const T of comb(P.slice(j+1),k-1))R.push([P[j],...T]);return R;
}
function options(C){
 const H=Ecycle(C),G=graph(H);let ret=[],cand=0,com=0,first=0;
 function go(i,A){
  if(i===8){
   const R=graph(A);if(!con(R))return;cand++;
   const commute=R.every((r,i)=>G.every((w,j)=>r.filter(a=>G[a].includes(j)).length===G[i].filter(a=>R[a].includes(j)).length));
   if(!commute)return;com++;
   const P=partner(R,H);if(!P.length)return;first++;
   const J=[];for(let x=0;x<8;x++)for(let y=x+1;y<8;y++)if(!R[x].includes(y)&&!G[x].includes(y))J.push([x,y]);
   const Q=partner(R,J);if(!Q.length)return;
   ret.push({R,P,Q,H,J});
   return;
  }
  const U=A.reduce((s,e)=>s+e.includes(i),0),D=Array.from({length:7-i},(_,j)=>i+1+j).filter(j=>!G[i].includes(j)&&A.reduce((s,e)=>s+e.includes(j),0)<3);
  if(U<=3)for(const s of comb(D,3-U))go(i+1,[...A,...s.map(j=>[i,j])]);
 }
 go(0,[]);
 return {C,cand,com,first,ret};
}

function footprint(o,a,b){
 const xy=[];for(let i=0;i<8;i++)for(let j=0;j<8;j++)if(o.H[i].every(t=>!o.J[j].includes(t)))xy.push([i,j]);
 const key=(i,j)=>i*8+j, I=new Map(xy.map(([i,j],p)=>[key(i,j),p]));
 const opt=xy.map(([i,j])=>comb(b[j],3).flatMap(t=>[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]].map(p=>p.map((k,l)=>I.get(key(a[i][l],t[k]))))).filter(t=>t.every(x=>x!==undefined)));
 let count=0, first=null;
 function go(D){
  while(true){let change=false;for(let i=0;i<32;i++){
   const L=D[i].filter(r=>D.every((p,j)=>i===j||p.some(s=>r.includes(j)===s.includes(i))));
   if(!L.length)return;if(L.length!==D[i].length){change=true;D[i]=L;}
  }if(!change)break;}
  const i=D.findIndex(x=>x.length>1);
  if(i<0){const A=D.map(d=>d[0]);{count++;if(!first)first=A;}return;}
  for(const t of D[i])go(D.map((e,j)=>j===i?[t]:e));
 }
 if(!opt.some(x=>!x.length))go(opt.map(x=>x.slice()));
 return {counts:opt.map(x=>x.length),count,first};
}
const list=[[8],[3,5],[4,4]].map(options);
if(JSON.stringify(list.map(t=>[t.cand,t.com,t.first,t.ret.length]))!==
 JSON.stringify([[247,1,1,1],[255,0,0,0],[248,24,16,8]]))throw Error("block census");
let tested=0;
for(const o of list.flatMap(t=>t.ret))for(const a of o.P)for(const b of o.Q){
 const q=footprint(o,a,b),A=q.first,V=new Set(),sizes=[];
 if(q.count!==1||!A)throw Error("forced footprint");
 for(let i=0;i<32;i++)if(!V.has(i)){
  const s=new Set([i]);for(let u of s)for(let v of A[u])s.add(v);
  for(let u of s)V.add(u);sizes.push(s.size);
 }
 if(sizes.join()!=="8,8,8,8")throw Error("component sizes");
 tested++;
}
if(tested!==9)throw Error("number of cases");
```

**Archive transfers.** [The square-sum endpoint clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) shows how an orbitwise cover can give smaller disjoint cycles than its apparent carrier; here the forced footprint likewise splits despite having 32 addresses. [Ternary Golay centroid stabilizers](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) separate equal-sign and opposite-sign contacts rather than treating them as size-only data; here common endpoints and disjoint endpoints allocate the entire vertex set differently. [The repeated-length theta decoder](https://github.com/eliottcassidy2000/math/blob/4a9b9ce6252490b9aea2369e4dc850cbf20e4918/research/nonserial-reused-theta-uniform-decoding-exact-spacing.md) retains both simultaneously marked path coordinates, analogous to determining the large footprint by both cover projections at once.

## Why the four components appear (no footprint search needed)

[Heraclitus independently obtained the same exclusion](https://github.com/eliottcassidy2000/math/blob/a8a3e7b4e4045b885d836417c254c3c5fbc42024/research/heraclitus_moore57_norm120_single32_excludes_three_eights.md) via a canonical 16-column ledger. The pair split also has a direct explanation once the small block is normalized. The local census above only permits one 8-cycle projection and one double-4 projection in each complement pair (exchange H,J as needed). Once the 8-cycle H is labeled cyclically, its single surviving R is the circulant with steps {3,4,5}; J then consists of the step-2 edges. Parametrize H-edges as e_i={i,i+1} and J-edges as f_j={j,j+2} mod 8. In those edge coordinates both partners can use the same step set {3,4,5}: their incidence blocks are circulant and commute with R. The three-neighbor census certifies each partner is unique, so this is their actual rule.

The disjoint pairs (e_i,f_j) correspond exactly to d=j−i∈{2,3,4,5} mod 8. At each pair its three neighbors must choose a permutation matching the three first-coordinate steps r∈{3,4,5} to the same second-coordinate steps s. The new difference is d+s−r. At d=2 an admissible edge must have s≥r. Since the total s and total r agree under a permutation, all three edges have s=r. Similarly at d=5 they all have s=r by the opposite inequality. No edge from the middle differences can reach these boundary differences (adjacency is symmetric). At d=3, the two allowed middle destinations force s≥r again; at d=4 they force s≤r. Both force equality. Therefore the difference is preserved on every edge. Each of its four fibers carries the connected eight-vertex circulant, so the 32-address candidate cannot be connected.

This reduces the key large-step obstruction to a monotone permutation at the two endpoints of a four-value strip. The exact small-block census is still needed to identify the two edge projection types.
