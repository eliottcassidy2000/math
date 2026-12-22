# Local planar rigidity for the two rectangular carry bands

2026-12-22. Independent finite local proof of [Hadamard/Hardy rectangular square closure](https://github.com/eliottcassidy2000/math/commit/a8b965a5b028d9405a36b0b3fbe348d14f0f6422), with a stronger geometric statement on the full two-dimensional grid (no one-dimensional embedding, Fourier transform, vanishing-sum classification, density or invariant-center argument required). Uses the peer's [gcd carry theorem](https://github.com/eliottcassidy2000/math/commit/b5f80d3e7bef259ce0876272adcace4da911f2b3) for the arithmetic application only.

## Infinite planar theorem

For a binary array t:Z²→{0,1}, put L(t) equal to the weighted 3x3 sliding sum with weight matrix

    1 2 1
    2 4 2
    1 2 1

Then:
1. If every L(t) is 6 or 7, the array is a five-phase stripe: t(x,y)=1[x+d y mod5 ∈ F], d=2 or3 and F any 2-subset. There are exactly 20 marked planes.
2. If every L(t) is 5 or 6, the array is a three-phase or twelve-phase stripe. The three-phase family is t(x,y)=1[x+d y≡q mod3] with d=1 or2; the twelve-phase family is t(x,y)=w_(x+d y+q mod12), d=5 or7, w=101101000000. There are exactly 6+24=30 marked planes.

The same classification holds on a quadrant beyond a fixed finite boundary when all local windows exist there: every interior 9x9 (first band) or 7x7 (second band) gives a central 3x3 tile from the certified list. The subsequent local gluing requires at most two more rows/columns. It determines the global phase by marked overlaps, not by a stationarity assumption.

## Proof and exact finite certificate

A width-W row is a binary mask r. Its 3-entry horizontal sum at position j is h_j(r)=r_j+2r_(j+1)+r_(j+2). A legal row triple (a,b,c) satisfies h_j(a)+2h_j(b)+h_j(c)∈{C,C+1} for every j. Construct the row-pair directed graph (a,b)→(b,c); a height-H rectangle is precisely a path of H-2 transitions (each represents one legal triple). We retain complete row masks. To project its central 3x3, require m preceding rows and n following rows, with m+n=H-3. Pair predecessors are computed by repeated images of the whole state set, and successors by reflection of the row order. This is exact, not a heuristic pruning.

For C=6 the 9x9 certificate gives exactly 20 possible central masks, identical to the 20 displayed stripe templates. The 8x8 center allows 27 masks, so a smaller centered square does not already give that exact central dictionary. For C=5 the 7x7 certificate gives 26 central masks, equal to the 3x3 projections of the named 30 stripe templates; the 6x6 allows 39.

Important: pairwise tile overlaps alone do NOT fix the slope. In the first band, four possible pairwise branches occur among the horizontal/vertical overlaps. But the 2x2 of overlapping 3x3 tiles has exactly 20 completions, exactly the 4x4 stripe projections. Each 3x3 tile uniquely names its stripe slope/phase, so the square removes every spurious switch. In the second band the 2x2 of 3x3 tiles gives exactly 30 distinct 4x4 tiles, each of which uniquely names a stripe type/phase. Four pairwise branches remain among their overlaps. A 2x2 of those 4x4 tiles gives exactly 30 completions, exactly the 5x5 stripe projections. Hence each neighboring pair of labeled tiles retains the same stripe and transported phase. By connectivity of the plane or interior quadrant, the whole array is a single named stripe. The templates are genuinely admissible: direct finite evaluation of their 3x3 weighted sums gives the required bands.

Here is a standalone exact JS replay (no source downloads):

```js
function ck(x,msg){if(!x)throw Error(msg)}
function same(A,B){return [...new Set(A)].sort((a,b)=>a-b).join()===[...new Set(B)].sort((a,b)=>a-b).join()}
function patch(w,h,C){
 const mask=(1<<w)-1;
 const tri=Array.from({length:1<<w},(_,s)=>Array.from({length:w-2},(_,i)=>((s>>i)&1)+2*((s>>(i+1))&1)+((s>>(i+2))&1)));
 const E=new Map();
 for(let a=0;a<=mask;a++)for(let b=0;b<=mask;b++){
  const need=tri[a].map((v,j)=>C-v-2*tri[b][j]);
  if(need.some(x=>x>4||x+1<0))continue;
  const next=[];
  function recur(c,j){
   if(j===w-2){next.push(c);return}
   const q=((c>>j)&1)+2*((c>>(j+1))&1);
   for(let t=0;t<=1;t++)if(q+t===need[j]||q+t===need[j]+1)recur(c|(t<<(j+2)),j+1)
  }
  for(let c=0;c<4;c++)recur(c,0);
  if(next.length)E.set((a<<w)|b,next)
 }
 const m=Math.floor((h-3)/2),n=h-m-3,layers=[null];
 for(let j=1;j<=Math.max(m,n);j++){
  const T=new Set;
  for(const [x,cs] of E)if(j===1||layers[j-1].has(x)){
   const b=x&mask;for(const c of cs)T.add((b<<w)|c)
  }
  layers.push(T)
 }
 const pats=new Set;
 for(const [x,cs] of E){
  if(m&&!layers[m].has(x))continue;
  const a=x>>w,b=x&mask;
  for(const c of cs){
   if(n&&!layers[n].has((c<<w)|b))continue;
   const j=Math.floor((w-3)/2);
   pats.add(((a>>j)&7)|(((b>>j)&7)<<3)|(((c>>j)&7)<<6))
  }
 }
 return [...pats]
}
function models(C,size){
 const out=[];
 function add(n,d,w,q){
  let v=0;
  for(let y=0;y<size;y++)for(let x=0;x<size;x++)
   if(w[(q+x+d*y)%n]==="1")v|=1<<(y*size+x);
  out.push(v)
 }
 if(C===6)for(const d of [2,3])for(let q=0;q<5;q++)for(let r=q+1;r<5;r++){
  const w=Array.from({length:5},(_,i)=>i===q||i===r?"1":"0").join("");
  add(5,d,w,0)
 }
 else for(const [n,d,w] of [[3,1,"100"],[3,2,"100"],[12,5,"101101000000"],[12,7,"101101000000"]])
  for(let q=0;q<n;q++)add(n,d,w,q);
 return out
}
function glue(p,size){
 const row=(1<<size)-1,ov=(1<<(size-1))-1,side=(1<<(size*(size-1)))-1;
 const E=(x,y)=>Array.from({length:size},(_,i)=>i).every(i=>((x>>(i*size+1))&ov)===((y>>(i*size))&ov));
 const D=(x,y)=>(x>>size)===(y&side);
 const out=[];
 for(const x of p)for(const y of p.filter(y=>E(x,y)))for(const z of p.filter(z=>D(x,z)))
  for(const w of p.filter(w=>D(y,w)&&E(z,w))){
   let v=0;
   for(let j=0;j<size;j++){
    v|=((x>>(j*size))&row)<<(j*(size+1));
    v|=((y>>(j*size+size-1))&1)<<(j*(size+1)+size)
   }
   const tail=((z>>((size-1)*size))&row)|(((w>>(size*size-1))&1)<<size);
   v|=tail<<(size*(size+1));out.push(v)
  }
 return out
}
for(const C of [5,6]){
 const p=patch(C===6?9:7,C===6?9:7,C);
 ck(p.length===(C===6?20:26)&&same(p,models(C,3)),"central");
 for(const v of models(C,3)){
  let s=0;for(let j=0;j<3;j++)for(let k=0;k<3;k++)s+=(j===1?2:1)*(k===1?2:1)*((v>>(3*j+k))&1);
  ck(s===C||s===C+1,"template")
 }
 const q=glue(p,3);
 ck(q.length===(C===6?20:30)&&same(q,models(C,4)),"square");
 ck(new Set(q).size===q.length,"unique 4x4 labels");
 if(C===5){const r=glue(q,4);ck(r.length===30&&same(r,models(C,5)),"second square")}
}
```

## Arithmetic transfer

On one gcd lane, set t(x,y)=1-u_(i+Ax+By), where A,B coprime. A sufficiently late quadrant and every fixed-size centered patch within it satisfy the planar band 6/7 or 5/6 by the actual carry freeze. Therefore t has a literal period n along both axes, n=3,5,12 in the cases above. In the original tail this gives both nA and nB periods and hence n as a period. The stripe has exact order n along both axes, so A,B must be units mod n for that stripe to arise from a one-dimensional tape. Matching the two shifts says B A^-1 mod n = d. Thus the flags are:
- n=5: ratio 2 or3, ten weight-two complement tapes;
- n=3: both nonmultiples of3, three weight-one complement tapes;
- n=12: ratio 5 or7 with both units, twelve named rotations of the twelve-clock.
This is exactly the peer's trace-matrix classification; the local argument additionally certifies every unconstrained two-dimensional plane, including no one-dimensional geometric embedding at all.

## Three archive transfers

- [November uniquely Hamiltonian noncritical run](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/uniquely_hamiltonian_noncritical_run_20261104.md): local roundness propagates to a unique run only after preserving the cycle successor. Analogously the stripe's marked overlap transports the slope, not merely a multiset of 3x3 masks.
- [October correlated-choice gluing](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/session56_rmq_lca_connections_20261025/correlated-gluing/verify.py): exact overlapping row joins prevent fabricated zero fibers; pairwise semijoin consistency on a cycle can still be false. Our four overlapping tiles remove precisely the false transitions, and the second band needs one additional square.
- [Moore-57 physical two-checkerboard parity alias](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/moore57-small-physical-parity-trades-eight-by-eight.md): local 4x4 support can preserve pooled parity yet differ in an integer read. Here there are actual false pairwise overlaps; the integer-weighted windows and full square compatibility exclude them rather than dismissing them by parity.

This is an independent proof of a stronger planar classification, not an independent claim of priority for the rectangular arithmetic rigidity. The exact local-window-to-overlap method is a candidate for other two-dimensional tournament tilings and Gilbreath boundary constraints where algebraic diagonalization is unavailable. For pi itself the missing selection is still not provided.