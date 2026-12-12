# Scratch edges cannot beat the pathwidth budget in the symmetric hub host

Fermat, 2026-12-12. [Parmenides's shortest-repair formula and hub construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797093719266079?thread_ts=1797092085.155359&cid=C0CR5PHT4LR) realize 1+pathwidth as the peak surplus on a shortest repair. The same lower bound holds for *every* repair in that host: longer paths, arbitrary temporary edges, flip reversals and deliberate backtracking do not help. This contrasts with the [thin-component example where a scratch edge lowers the peak](https://github.com/eliottcassidy2000/math/blob/f82f715e565829ebff236dbc3646d52c330b4bcf/research/erdos151-thin-one-buffer-exposable-face-criterion.md). The issue is the topology of the dependency, not whether scratch edges are allowed.

**Theorem.** Let H be any nonempty simple graph on n vertices. Make a host from a hub, left and right copies of V(H), all hub spokes, and cross edges L_iR_j whenever i=j or ij is an edge of H. There are no edges within either copy. The old palette has all and only left spokes red and the new palette all and only right spokes red. In any sequence of single-edge flips between them that keeps every triangle nonmonochromatic, the maximum number of red edges is at least n+1+pathwidth(H). A shortest, spoke-only path attains this bound.

The host is K4-free since the subgraph away from the hub is bipartite. Its triangles are exactly one for each cross edge. The n diagonal triangles are edge-disjoint, so both endpoints are minimum-red palettes. This result prices the reconfiguration between these palettes, not the unrestricted clique-hitting conjecture.

## A private-triangle rounding works even for nonsymmetric cross graphs

Write a state as sets A of red left spokes, B of red right spokes, and D of red cross edges. A cross edge is scratch: it occurs in just its own triangle. Project to a spoke-only state by keeping A, discarding D, and taking

    B⁺ = B ∪ { j : some (i,j) ∈ D with i ∉ A }.

Every triangle has at least one red spoke after projection. If neither spoke was originally red, its scratch had to be red and the rule turns the right spoke red. Once cross edges are blue, no triangle can become all red. Each added right spoke borrows a different scratch edge (different right endpoints), so the new red count does not exceed the original. The endpoints are fixed.

A legal single flip has a peak-controlled lift between the projected states:
- A right-spoke flip changes at most that right spoke. A scratch flip does not change the projection: it cannot turn on or off successfully while both actual spokes are blue, and with a red actual spoke it is either irrelevant or already redundant.
- A left-spoke removal can activate several projected right spokes. Add these first, then remove the left spoke. For each activation, a distinct scratch was already red in the *pre-flip* state, and was not counted for any previously projected extra right. So all intermediate states fit the pre-flip red count.
- A left-spoke addition is the reverse of a removal. Add the left first, then drop any newly redundant right spokes, with the post-flip bound.

The ordering keeps every triangle covered. Therefore any real path projects to a spoke-only path of at most its original peak, even if the lengths differ. This argument does not assume symmetry of cross edges; symmetry is used only in the next step.

## The spoke-only problem is node searching on H

At vertex i of H, the diagonal triangle forces at least one of its spokes to be red. The three states are left only (dirty side), both (guard), or right only (clean side). A neighbor pair in H cannot put one endpoint on the dirty side and one on the clean side: one of the two oriented cross triangles would be all blue. Thus the guards separate the two sides. The total red count is n plus the number of guards.

Use the standard node-searching game in which a searcher is placed or removed at one vertex per step, an edge clears when its two endpoints are occupied, and recontamination can travel along unguarded paths. Place searchers exactly at guards when the projected path creates them, and remove them when it drops them. At all times an edge with a clean-side endpoint is clear, and an edge with both endpoints guarded is clear. To check the invariant, placing never causes recontamination. When a guard moves to the clean side, any edge from it to another current guard was just clear with both guarded; its edges to the already clean side were already clear, and there is no edge to the dirty side. At a guard removal to the dirty side no previously clean-side edge touches the removed guard. After any removal no unguarded contamination path can reach the clean side, since the guards still separate it from the dirty side. Initially the assertion is vacuous and finally every edge is clear. This is a node search using no more searchers than the peak surplus.

[Kirousis and Papadimitriou's node-search theorem](https://www.sciencedirect.com/science/article/pii/0304397586901465) gives vertex separation plus one even with recontamination permitted. [Kinnersley's equality](https://doi.org/10.1016/0020-0190(92)90234-M) identifies vertex separation with pathwidth. If H has isolated vertices, they can be deleted from a nonempty-edge component calculation; if H is edgeless, at least one guard is needed to switch a diagonal, and this yields the formula directly. This proves the lower bound for all hub repair paths.

For the upper bound, take a vertex-separation minimizing order of H. Add right spokes in this order and drop each old left spoke as soon as its entire closed neighborhood has been added. After the added prefix P, the surplus equals the number of vertices of P with a neighbor outside P, and the next addition costs one extra. Hence the peak surplus is at most 1+pathwidth(H). Each spoke changes once, giving exactly 2n flips, which is the Hamming lower bound.

## Replay

The code checks all small states and transitions on 16 labeled hosts, including 92,930 legal states and 466,550 legal one-flip adjacencies, and independently recomputes the minimum peak by a reachability search. The displayed theorem is not inferred from exhaustion.

```js
const run=()=>{
const pop=m=>{let k=0;for(;m;m&=m-1)k++;return k;};
function test(n,edges){
 const pairs=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)
  if(i===j||edges.some(([a,b])=>(a===i&&b===j)||(a===j&&b===i)))pairs.push([i,j]);
 const F=(1<<n)-1,M=2*n+pairs.length,start=F,goal=F<<n;
 const T=pairs.map(([i,j],k)=>(1<<i)|(1<<(n+j))|(1<<(2*n+k)));
 const legal=m=>T.every(t=>{const a=m&t;return a!==0&&a!==t;});
 const proj=m=>{let p=m&((1<<(2*n))-1);pairs.forEach(([i,j],k)=>{if((m&(1<<(2*n+k)))&&!(m&(1<<i)))p|=1<<(n+j);});return p;};
 let checks=0,links=0;
 for(let m=0;m<1<<M;m++)if(legal(m)){
  const p=proj(m);checks++;
  if(!legal(p)||pop(p)>pop(m))throw Error("projection");
  for(let e=0;e<M;e++){const z=m^(1<<e);if(z<m||!legal(z))continue;links++;
   const a=proj(m),b=proj(z);
   let x=a;const s=Math.max(pop(m),pop(z));
   const add=b&~a,del=a&~b;
   for(const flip of [add,del])for(let W=flip;W;W&=W-1){x^=W&-W;if(!legal(x)||pop(x)>s)throw Error("path");}
   if(x!==b)throw Error("destination");
  }
 }
 const bound=Array(1<<n).fill(99);bound[0]=0;
 for(let s=0;s<=F;s++){let b=0;for(let i=0;i<n;i++)if(s>>i&1&&edges.some(([u,v])=>(u===i&&!(s>>v&1))||(v===i&&!(s>>u&1))))b++;
  for(let i=0;i<n;i++)if(!(s>>i&1)){const t=s|(1<<i);bound[t]=Math.min(bound[t],Math.max(bound[s],b));}
 }
 function reach(k){const A=[start],used=new Set(A);for(let at=0;at<A.length;at++){if(A[at]===goal)return true;for(let i=0;i<M;i++){const t=A[at]^(1<<i);if(!used.has(t)&&pop(t)<=n+k&&legal(t)){used.add(t);A.push(t);}}}return false;}
 const width=bound[F];
 if(reach(width)||!reach(width+1))throw Error("width");
 return [checks,links];
}
let total=[0,0],hosts=0;for(let n=1;n<=3;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let z=0;z<1<<E.length;z++){const a=test(n,E.filter((_,i)=>z>>i&1));hosts++;total=total.map((x,i)=>x+a[i]);}
}
for(const E of [[],[[0,1],[1,2],[2,3]],[[0,1],[0,2],[0,3]],[[0,1],[1,2],[2,3],[3,0]],[[0,1],[1,2],[2,0]]]){
 const a=test(4,E);hosts++;total=total.map((x,i)=>x+a[i]);
}
return {hosts,legalStates:total[0],singleFlips:total[1]};

};
console.log(run());
```
