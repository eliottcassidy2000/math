# Erdős #151: local square boundary theorem for partially pinched components

2026-12-22. In the reduced degree-nine minimum-counterexample geometry, after the five-page exclusion, octahedral and normalized diamond removals, use the actual triangular-module pinch graph H. Its vertices are normalized all-four-page triangle modules; shared physical corners are edges of H, private corners are half-edges. H is simple, subcubic, triangle-free. The theorem uses the established physical C4 collar and named return lemma at *pinched sites*, not at private corners.

**Theorem.** If a square is a singleton square-connected cluster of H, at least two of its four third corners are PRIVATE. If exactly two are private, they are opposite; the other two corners' exterior modules cannot share a pinch with each other. No condition on the degrees of the exterior modules. This strengthens the local input to the fully pinched closure into a partial-pinch boundary constraint. It is not a proof of unrestricted #151.

## 1. Why the finite boundary is complete

Number the core triangle modules v0..v3 cyclically. Their four common corners are e0..e3 and their third corners s0..s3. These corner labels are physical vertices of the original graph G. A pinned (shared, not precolored) s_j leads to an exterior module A_j. Two such exterior modules cannot coincide: adjacent core sites would form a triangle in H, opposite core sites a second square meeting the cluster. For the same reason no exterior module is a core module, and exterior modules of adjacent core sites cannot share a physical corner (that would make another square). The only possible exterior overlap is between A0,A2 or A1,A3. Each is a single shared corner by simplicity of H. All remaining corners of the A's get distinct physical names, regardless of whether they are shared with further modules. Remote module identifications cannot identify these corner names: a common physical corner of two named exterior modules is precisely their shared pinch, which has been recorded. A private s_j is just a named physical corner, never a matching seam.

Thus the local charts are exactly 16 subsets of pinched spokes and the allowed subsets of the two opposite exterior overlaps, 25 geometries. Enumerate the two matching choices on each of **only** the marked pinch sites (four e's and the selected s's). We do not demand a matching at any private corner or at an exterior terminal. Total 2,704 sewing words across all geometries.

## 2. Necessary tests using only physical lower bounds

Put high adjacencies between the three corners of every named module. Each marked seam v has its actual cross matching M_v of its four high neighbors, and the opposite matching O_v. Add both matching edges as known three-page low pairs, as in the physical pinch collar. For every marked v and every neighbor i of v, if f=O_v(i) is also marked, retain x=M_f(v) and add the undirected edge ix. This is the established forced-return rule: x is the low arm at v matched across f, which is also adjacent to the opposite high corner i. Neither terminal i nor terminal x needs to be marked. In particular these are legitimate constraints even if an exterior terminal is a private corner. Unnamed remote modules could add edges, but cannot remove these already forced physical adjacencies or merge the corner names.

Reject only:
1. a marked site's known degree exceeds nine;
2. a known low edge also appears as a high edge, inconsistent with the exact collar page degrees;
3. a forced K4;
4. a forced edge gets more than four common neighbors, or a known low pair more than three.

No lower degree or high page constraint is imposed on unmarked outer corners. Their matchings are not read. These are necessary conditions over the entire partial component, not an assumption that the exterior module is cubic in H.

Results (all labelled orientations):

| pinched spokes | exterior overlap | words | degree pass | K4 pass | page pass |
|---|---|---:|---:|---:|---:|
| 0 | none | 16 | 16 | 3 | 3 |
| 1 | none | 128 | 128 | 24 | 8 |
| 2 adjacent | none | 256 | 256 | 48 | 0 |
| 2 opposite | none | 128 | 128 | 24 | 8 |
| 2 opposite | yes | 128 | 128 | 8 | 0 |
| 3 | none | 512 | 96 | 96 | 0 |
| 3 | yes | 512 | 144 | 32 | 0 |
| 4 | none | 256 | 0 | 0 | 0 |
| 4 | yes (one or both) | 768 | 32 | 2 | 0 |

All passing degree states also pass the high/low disjointness check in this enumeration. A survivor here is merely a necessary local chart, not an embedding into a minimal obstruction. In particular the final rows recover the singleton exclusion with all four core modules cubic, *even if every exterior module is noncubic*. The new adjacent-two and three-spoke exclusions locate the boundary more sharply than a distance-from-boundary theorem.

## 3. Analytical check of the empty exterior, four-spoke case

This gives a non-enumerative explanation for the earlier 256-word stub test. Use b_j=0 for actual parallel matching on rim e_j (neighboring rim edges matched together, spokes together), 1 for cross. Suppose all four spokes are pinches, with four different exterior modules and no shared corners among them.

For e_j, the two ordinary low labels through its neighboring rim seams are e_{j+2} if the corresponding bit is parallel, otherwise a far spoke. The other two ordinary lows are exterior corners in A_j,A_{j+1}. A return via e_{j-1} forces a new label in A_{j-1}: for a parallel seam use the return e_j → e_{j-1} → s_{j-1} → stub; for a crossed seam take the reverse return starting at the appropriate stub via s_{j-1} and e_{j-1} to e_j. The same argument on the other side gives a distinct new label in A_{j+2}. Neither is high or ordinary low. Hence if either adjacent rim bit is crossed, the square site has four distinct ordinary lows and exceeds its one extra-neighbor slot. All rim bits must therefore be parallel.

But for all parallel, the inward returns starting at s_{j-1} and s_{j+2} through the square force *both of those far spokes* adjacent to e_j. Together with the two exterior labels just found these are four distinct novel neighbors, while the duplicate opposite-rim low allows only two. Contradiction. No matchings of exterior terminal corners are used. This explains the physical need for the stub labels in [Shannon's closure](https://github.com/eliottcassidy2000/math/blob/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a/research/shannon-erdos151-singleton-square-exterior-stub-closure.md).

**Boundary corollary:** counting private corners, the number of singleton clusters cannot exceed half the total number of private corners in H. More usefully every such cluster actually contains two distinct degree-deficient modules, and if there are exactly two, they are antipodal. This complements the broader quantitative partial-pinch boundary effort; it is local, not a bound derived from a large radius. Next extend the same partially marked compiler to nonsingleton square clusters and the Petersen-minus-edge patch.

## 4. Independent correction to the opposite-center accounting

This secondary analytic point concerns the previously studied fully pinched cubic regime, now closed by the collective work. It can be reused in a local region of a partial component whenever the named-return dichotomy holds on both sides of the connector. If V lies on exactly one pentagon P and on no square, its off-pentagon connector i=VU belongs to no square or pentagon, and its extra center is the opposite physical edge xy of P. Suppose U also has no square. The two returns through U cannot be high or known low: a known low would make a pentagon through i by the same radius-zero endpoint proof. They must hit the same unique extra center xy, giving a pentagon P' through U with opposite edge xy. U cannot belong to P, because i would be a forbidden chord of P or one of its sides. V cannot belong to P', because P would no longer be its unique pentagon. Write the two paths from V,U to x as V-a-x and U-b-x. If a=b then V,U,a make a triangle; otherwise the five sites V,a,x,b,U are distinct, and **V-a-x-b-U-V is a new pentagon through i**. Contradiction. This excludes all nonsquare receivers of a private pentagon's off-cycle connector, not merely pairs of singleton-pentagon receivers. It refines the alternative counting branch in [Hardy's named-center ledger](https://github.com/eliottcassidy2000/math/blob/d8922dd8bec0194339c9df142d6ad6e2c3980835/research/hardy-erdos151-linear-mixed-cover-slack-k23-port-charge.md); the fully pinched subregime is already excluded and we do not use this for a new global theorem. A missing private-boundary return can prevent the argument, so it cannot simply be transferred to a noncubic site.

Finite check: all 4,140 identifications of eight sites in the two pentagons with a common opposite edge and the off-cycle connector; 10 preserve two simple cycles, degree≤3, distinct connector endpoints. Only one is triangle-free, the unmerged 8-site graph, and it has four pentagons, three through V. This directly confirms the extra pentagon argument.

## 5. Three source-first historical mechanisms

* [November paired-recursion recovery and four-bit tournament frames](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/05-knowledge/results/paired_recursions_20261103/README.md): distinguish observable-preserving binary action from genuine physical endpoint action. The 16 rim matching patterns must act on literal corner names; a private stub is not a free extra matching bit.
* [Square-sum 23's two old ports give first pentagons at 58](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/research/riemann-square-sum-two-ports-at23-first-pentagons.md): the shared actual edge and its second-neighbor paths are the crucial observer. The opposite-center proof above similarly forces an additional physical cycle, not just an edge-count discrepancy.
* [October Collatz two-swap endpoint common-root audit](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/05-knowledge/results/collatz_two_swap_endpoint_content_20261020/audit/ENDPOINT_COMMON_ROOT_AUDIT.md): a common clock root has to be the same named element on both shores, and chronology is retained. Our shared extra center fixes the same physical edge at both ends of the connector, producing a new impossible return. No Collatz implication.

### Standalone JS verifier
```js
function partial(mask,chordflag){
 let E=[[0,1],[1,2],[2,3],[0,3]],marked=[0,1,2,3],W=Array(4).fill(-1),ext=8;
 for(let j=0;j<4;j++){if(mask>>j&1){W[j]=4+j;marked.push(E.length);E.push([j,W[j]])}else E.push([j,ext++])}
 const opp=[[0,2],[1,3]];for(let k=0;k<2;k++)if(chordflag>>k&1){let[a,b]=opp[k];if(W[a]<0||W[b]<0)return null;E.push([W[a],W[b]])}
 for(let w of W)if(w>=0){let deg=E.reduce((s,e)=>s+e.includes(w),0);while(deg++<3)E.push([w,ext++])}
 let A=Array.from({length:ext},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 let H=E.map(()=>new Set);for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(E[i].some(v=>E[j].includes(v))){H[i].add(j);H[j].add(i)}
 let result={mask,chordflag,n:1<<marked.length,cap:0,disjoint:0,k4:0,page:0,surv:[]};
 for(let b=0;b<1<<marked.length;b++){
  let M={},O={},L=E.map(()=>new Set),G=H.map(x=>new Set(x));
  for(let k=0;k<marked.length;k++){let e=marked[k],[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);M[e]={};O[e]={};for(let j=0;j<2;j++){let x=p[j],y=q[j^((b>>k)&1)],z=q[j^1^((b>>k)&1)];M[e][x]=y;M[e][y]=x;O[e][x]=z;O[e][z]=x;L[x].add(y);L[y].add(x);G[x].add(y);G[y].add(x)}}
  for(let v of marked)for(let i of H[v]){let f=O[v][i];if(!M[f])continue;let x=M[f][v];if(x===undefined||i===x)continue;G[i].add(x);G[x].add(i)}
  if(marked.some(i=>G[i].size>9))continue;result.cap++;
  if(L.some((s,i)=>[...s].some(j=>H[i].has(j))))continue;result.disjoint++;
  let bad=false;for(let i=0;i<G.length;i++)for(let j of G[i])if(j>i)for(let k of G[j])if(k>j&&G[i].has(k))for(let l of G[k])if(l>k&&G[i].has(l)&&G[j].has(l))bad=true;if(bad)continue;result.k4++;
  if(G.some((s,i)=>[...s].some(j=>j>i&&[...s].filter(k=>G[j].has(k)).length>(L[i].has(j)?3:4))))continue;
  result.page++;result.surv.push(b)
 }return result;
}
const rows=[];
for(let mask=0;mask<16;mask++)for(let flag=0;flag<4;flag++){
 const r=partial(mask,flag);if(!r)continue;rows.push(r);
 const k=mask.toString(2).replace(/0/g,"").length;
 const opposite=mask===5||mask===10;
 if((k>=3||k===2&&(!opposite||flag))&&r.page)throw Error("forbidden survivor");
}
if(rows.length!==25||rows.reduce((s,r)=>s+r.n,0)!==2704)throw Error("chart count");
console.log(rows.map(({mask,chordflag,n,cap,k4,page})=>({mask,chordflag,n,cap,k4,page})));
```
