# Early star-cut checks beat the tree-first constant and have a sharp leading term

**Proved.** Recover an n-by-n zero-margin array over any nontrivial finite abelian group, with at most one wrong whole-token reply. There is a fully interleaved strategy using

    (n−1)^2 + 2√n + O(log n)

reads. This strictly improves the sharp tree-complement-first overhead 2√(2n) of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/18105095a3a074a552aacc580a76e5c192011710) and [Euclid](https://github.com/eliottcassidy2000/math/commit/698f0c53ca14e88acc97690a063efe0a7a65a074). It does not contradict those lower bounds: here the first cut is fully checked while the unread graph still has many cycles. [Cauchy independently obtains the same unrestricted upper bound](https://github.com/eliottcassidy2000/math/commit/64f8b81f0d67acd44172c9cc1a05e64f79481a14). The added lower bound below proves the coefficient 2 is sharp for all early star-peeling schedules, even with arbitrary adaptive completion after the first failed cut. No sharp lower bound for unrestricted strategies is claimed.

The reason is asymmetric. At a flagged cut, one endpoint is in the one star just removed, but the other is still in a complete bipartite graph with many unread degrees of freedom. Use the retained degrees of freedom to organize the second endpoint search *after* seeing the error. A tree-first strategy already spent that freedom and may face two large leaf banks.

## 1. A cut check costs one read above information rank

Orient each cell from its row vertex to its column vertex. Zero margins say the flow has zero divergence. At a clean stage we have an untouched complete bipartite block U, with all its external edges known. Partition its vertices into connected induced blocks S and V; singleton vertices count as connected. Read **all** edges of U crossing this partition. Add their signed contributions to the already known external contributions at S. The result must be zero by conservation. If this is the first failed check, the one wrong reply was on a newly read crossing edge, and its signed error is exactly the nonzero discrepancy. If a check passes, all reads made at this cut were truthful: a single nonzero error cannot cancel in that flux sum.

Let c be the number of newly read crossing edges. The cycle ranks of the two connected blocks sum to the old rank minus c−1. Thus the cut uses c−1 reads charged to information rank and one extra check. This accounting holds over any finite abelian group: a spanning forest determines the dependent edge values by stripping leaves, with all other coordinates free. It also holds for later localization cuts, once the lie is known to be spent.

On the clean branch, choose S to be one star: a center from one side and a leaf bank from the other. Its entire internal completion is then forced after the check; do not read those edges. Continue on V, which is still an unfinished complete bipartite block.

## 2. Repair the first flagged cut

Suppose the just-peeled star has a leaves. All future replies are truthful. For each of its leaf edges compare a real read against the value forced by that leaf's margin using the reported boundary. Exactly the leaf incident to a wrong cross-edge disagrees, if there was one; otherwise the star center is the endpoint. This costs at most a extra reads and determines the color of the other endpoint as well.

The other endpoint is in the remaining complete bipartite block V. Its reported boundary has one signed error incident to that endpoint. Split the remaining row and column sets into nearly equal halves simultaneously, until one color has size one in the active block. At each step query all crossing edges of the current split. The truthful new values, combined with the previously reported external values, give nonzero net boundary flux on a half exactly if it contains the endpoint. Only recurse there; keep the other connected component for later completion. Each split costs one beyond the rank budget, regardless of how many actual edges it reads.

Our schedule ensures V begins this search with the two color counts within a factor two. After q splits either count is between the floor and ceiling of its initial count divided by 2^q. At most ceil(log₂ n) splits are required; once one count is one, the other is at most four. Finish by at most four direct star-edge comparisons (or zero if the needed color has only one vertex). This locates the wrong entry. Correct its amount using the signed flux of the original failed check. Now fill every unfinished component by a tree-complement basis and conservation. Previously derived clean stars stay valid.

The factor-two size condition is what makes the second endpoint logarithmic. In particular this is not a claim that arbitrary leaf queries on a previously chosen tree can be batched.

## 3. A descending asymmetric peel schedule

Take h least with n≤h(h+1). When the remaining block is square r-by-r, run s=h,h−1,…,2, maintaining r≤s(s+1). If r≤s(s−1), do nothing at this stage. Otherwise put

    a = r−s(s−1)−1,   so 0≤a≤2s−1.

Peel a row center with a column leaves; next peel a column center with a row leaves. The remaining square has side s(s−1). Each operation is valid, even if a=0 (a singleton). Moreover a≤r/2: writing d=r−s(s−1)≤2s, the inequality reduces to d≤s(s−1)+2, true for s≥2. After the first peel the rectangular remainder therefore has color counts within a factor two; after the second it is square.

On a clean run there are at most 2(h−1) extra cut checks; the final block has side at most 2. One 2-by-2 token, read three times and then completed, handles a still-unused lie at a cost of two beyond rank. Equivalently in the star-peeling class, peel a singleton by reading its two incident edges; if the cut fails, one more truthful cell resolves which was wrong. If a cut first flags at stage s, at most 2(h−s)+2 peel checks have been made. Adding at most a leaves costs at most 2h+1 so far; the remaining localization costs at most ceil(log₂ n)+4 beyond rank. Thus a concrete total bound is

    (n−1)^2 + 2h + ceil(log₂ n) + 5.

All the independent-crossing and final-basis reads together contribute exactly the original cycle rank, irrespective of the chosen repair branch. This is the distinction from the [tree-first schedule](https://github.com/eliottcassidy2000/math/commit/9c320cae7ba3709f515d2316252be2777cc628ba): charging each newly selected complete-bipartite cut in full to overhead would miss which coordinates it has already determined.

## 4. Sharp leading constant for peeling one verified star at a time

Consider the following precise strategy class, which includes the construction. On the truthful branch the unread region is one complete bipartite graph. A step chooses one induced star (possibly a singleton), reads its cut into the remaining connected block once per edge, and checks the signed total. No other new edges are read within that step. After a clean check the remaining block is still untouched. Stop removing stars once that block is itself a star. After a failed check, allow arbitrary adaptive coordinate repair, including rereads. The clean-branch choices can depend on all earlier answers.

Let C be the strategy's worst excess beyond (n−1)^2. Fix a truthful input and its clean peeling transcript. At step j let the star S have a leaves and remaining block V have both colors. Suppose S is row-centered at r, with leaves c_i. Pick a row r' and a column c' of V. For each i, add the same nonzero amount around the four-cycle on rows r,r' and columns c_i,c'. Relative to the fixed truthful input, all these alternative phases change the shared cross edge (r,c') by the same amount and the shared internal edge (r',c') by the opposite amount. The only other altered cross edge is (r',c_i). A common failed transcript reports the shared altered value at (r,c') and the unaltered values everywhere else; each candidate has exactly one lie at its own (r',c_i). All earlier cuts agree with the fixed truthful input. The same construction works with colors exchanged.

Every subsequent question outside V either is constant across this family or isolates just one candidate, by asking about its changed leaf edge or its wrong cut entry. Questions inside V cannot locate i: the affine space of compatible completions inside V is the same for all candidates. In fact one can freely add any internal cycle flow of V without affecting any earlier answer or the candidate index. Thus the repair must spend at least a−1 outside queries in the worst case, and at least the full remaining cycle rank inside V on that same branch (otherwise an unread internal cycle could change the phase without changing the transcript). The preceding crossing reads cost the original rank minus the remaining rank, plus j. Hence a≤C−j+1.

There are two terminal cases to cover. If V is a singleton, the graph just before the cut was not a star, so the singleton has the same color as the center of S. Use two leaves of S and its center plus that singleton. One leaf is the common anchor and each other leaf gives an alternative wrong crossing edge; there are a−1 candidates, so a≤C−j+2. Finally, if the last untouched star V has b leaves and is not a singleton, the preceding graph had both color counts at least two. Hence the preceding S contains a vertex of the center's color. Apply the same anchored four-cycle construction with two leaves in V and the two centers chosen one in each side. It gives b−1 alternatives and therefore b≤C−t+2, where t is the number of clean peel checks. If the terminal star is a singleton its leaf count is zero. These arguments also allow the original clean flow to be nonzero, since the alternatives are obtained by adding conserved cycles.

The t peeled stars plus the final star partition all 2n row and column vertices. Thus their leaf counts sum to 2n−(t+1), and t≤C. Using the relaxed per-step bounds,

    2n−(t+1) ≤ Σ_(j=1)^t (C−j+2) + C−t+2
              ≤ C²/2 + 3C/2 + 2.

It follows that C≥2√n−O(1), matching the leading coefficient of the explicit peel schedule. This does not impose star-peeling on unrestricted protocols: a clean step could instead split off a dense component and keep both branches alive, or use other dependent checks.

## Archive draws

- [Split and nonsplit Pollock nodes](https://github.com/eliottcassidy2000/math/commit/652f60a3c452f48d878a0db886bd00140956e704) retain the exact extra digit where two Platonic-pair nodes first separate. Here a validated cut tells exactly which side still carries the boundary discrepancy; it does not identify the node or prime statistics.
- [Borsuk overlap certificates](https://github.com/eliottcassidy2000/math/commit/977153d3e4bd10aa9ec0f61a45c3433d5fbb37d7) keep the chord scale in a local witness instead of applying a global unit estimate. The corresponding caution here is to preserve the actual aspect ratio after a peel, otherwise the terminal endpoint search can silently become linear.
- [Runner divisor and witness separation in the defect-14 family](https://github.com/eliottcassidy2000/math/commit/2f11d9615de9fdc160b003670e91ee3c20293663) separates filtering addresses from producing a witness. Here detecting a bad cut certifies that the lie is spent but does not locate either endpoint; the two subsequent reads have different geometry.

## Literal replay

Enumerated every location of one wrong read along the truthful query schedule and every nonzero error amount for F₂, F₃, and F₅ on twelve sizes through n=37. The code executes coordinate queries, verifies the recovered nonzero flow, and counts both rank and overhead implicitly by actual reads. There are 21,098 trials and 17,565,464 actual token queries in the replay. No large-n extrapolation is used in the proof.

```js
const range=n=>Array.from({length:n},(_,i)=>i),mod=(x,p)=>(x%p+p)%p;
function run(n,p,fault,err){
 const X=range(n).map(i=>range(n).map(j=>mod((i===n-1?-(n-1)*(n-2)/2:i)*(j===n-1?-n*(n-1)/2:j+1),p)));
 const Y=range(n).map(()=>Array(n).fill(null)), all=range(n);
 let reads=0,cutchecks=0,hit=0,pre=0;
 const raw=(i,j)=>mod(X[i][j]+(reads++===fault?err:0),p);
 const ask=(i,j)=>Y[i][j]=raw(i,j);
 const value=(r,c)=>{if(Y[r][c]===null)throw Error('missing boundary');return Y[r][c];};
 const cut=(A,B)=>{
  for(const i of A.R)for(const j of B.C)ask(i,j);
  for(const i of B.R)for(const j of A.C)ask(i,j);
  cutchecks++;
  let s=0;
  for(const r of A.R)for(const c of all)if(!A.C.includes(c))s+=value(r,c);
  for(const c of A.C)for(const r of all)if(!A.R.includes(r))s-=value(r,c);
  return mod(s,p);
 };
 function leaf(r,c,isRow){let s=0;if(isRow){for(const j of all)if(j!==c)s+=value(r,j);}else for(const i of all)if(i!==r)s+=value(i,c);return mod(-s,p);}
 function endpoint(S,want){
  // want=-1 means the color of the endpoint is not yet known.
  if(S.R.length===1 && S.C.length===0)return [0,S.R[0]];
  if(S.C.length===1 && S.R.length===0)return [1,S.C[0]];
  if(want===0&&S.R.length===1)return [0,S.R[0]];
  if(want===1&&S.C.length===1)return [1,S.C[0]];
  if(S.R.length===1){
   const r=S.R[0];
   for(const c of S.C){const x=leaf(r,c,false);if(ask(r,c)!==x)return [1,c];}
   if(want===1)throw Error('no column leaf');return [0,r];
  }
  if(S.C.length===1){
   const c=S.C[0];
   for(const r of S.R){const x=leaf(r,c,true);if(ask(r,c)!==x)return [0,r];}
   if(want===0)throw Error('no row leaf');return [1,c];
  }
  throw Error('not star');
 }
 function locate(U,color,done){
  if(U.R.length===1||U.C.length===1){done.push(U);return endpoint(U,color);}
  const a=U.R.length>>1,b=U.C.length>>1;
  const A={R:U.R.slice(0,a),C:U.C.slice(0,b)},B={R:U.R.slice(a),C:U.C.slice(b)};
  const nz=cut(A,B)!==0;done.push(nz?B:A);
  return locate(nz?A:B,color,done);
 }
 function finish(U,repeat){
  if(!U.R.length||!U.C.length)return;
  const r=U.R[0],c=U.C[0];
  for(const i of U.R.slice(1))for(const j of U.C.slice(1)){
   if(repeat){let a=raw(i,j),b=raw(i,j),d=raw(i,j);Y[i][j]=a===b||a===d?a:b;}
   else ask(i,j);
  }
  for(const i of U.R.slice(1))Y[i][c]=leaf(i,c,true);
  for(const j of U.C.slice(1))Y[r][j]=leaf(r,j,false);
  Y[r][c]=leaf(r,c,true);
 }
 function peel(S,U){
  pre++;const d=cut(S,U);
  if(!d){finish(S,false);return false;}
  hit=pre;
  const v=endpoint(S,-1),done=[],w=locate(U,1-v[0],done);
  const r=v[0]===0?v[1]:w[1],c=v[0]===1?v[1]:w[1];
  Y[r][c]=mod(value(r,c)-(v[0]===0?d:-d),p);
  finish(S,false);for(const T of done)finish(T,false);
  return true;
 }
 let h=1;while(h*(h+1)<n)h++;
 let U={R:all,C:all},stop=false;
 for(let s=h;s>=2&&!stop;s--){
  const r=U.R.length;if(r<=s*(s-1))continue;
  const a=r-s*(s-1)-1;
  let S={R:U.R.slice(0,1),C:U.C.slice(0,a)},T={R:U.R.slice(1),C:U.C.slice(a)};
  if(Math.max(T.R.length,T.C.length)>2*Math.min(T.R.length,T.C.length))throw Error('ratio');
  if(peel(S,T)){stop=true;break;}
  S={R:T.R.slice(0,a),C:T.C.slice(0,1)};
  U={R:T.R.slice(a),C:T.C.slice(1)};
  if(peel(S,U)){stop=true;break;}
 }
 if(!stop)finish(U,true);
 if(String(X)!==String(Y))throw Error(JSON.stringify({n,p,fault,err,X,Y,reads,hit}));
 const bound=(n-1)**2+2*h+Math.ceil(Math.log2(n))+6;
 if(reads>bound)throw Error('budget');
 return [reads,cutchecks,hit];
}
let trials=0,queryChecks=0,log=[];
for(const n of [2,3,4,5,6,7,9,12,16,21,28,37]){
 let best=0;
 for(const p of [2,3,5]){
  const use=run(n,p,-1,1)[0];
  for(let f=-1;f<use;f++)for(let e=1;e<p;e++){
   const [k]=run(n,p,f,e);trials++;queryChecks+=k;best=Math.max(best,k);
  }
 }
 log.push([n,best,best-(n-1)**2]);
}
console.log(JSON.stringify({trials,queryChecks,log}));
```
