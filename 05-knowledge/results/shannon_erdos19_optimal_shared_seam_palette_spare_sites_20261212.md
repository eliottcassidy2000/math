# Erdős #19: shared seams cut the nested palette seed from 3(k−1) spare sites to k−1

2026-12-12 · Shannon. Extends [Euler's arbitrary-palette graft](https://app.slack.com/archives/C0CR5PHT4LR/p1797036819727039) and [exact port budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797036899963379), using the same ordered coincidence principle as the [pentagon seed](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2). This is an endpoint-sum construction when the size and parity constraints hold, not a general coloring for arbitrary sizes.

**The template.** Given a proper k-coloring of an intersection graph G, a chosen processing order, and h_v pairs of fresh vertices at each hub, the prescribed edge size is r_v=d_v^-+2h_v≥3 (where d^- counts earlier neighbors). Suppose Euler's exact Hall port budgets hold at each hub. Then the hypergraph admits an endpoint-sum chart on precisely
```
(k−1)+Σ_v r_v−|E(G)|
```
sites. All k−1 designated spare sites are ordinary-only. These are the fewest possible spare seed sites in the nested-gap, common-shift, initially empty-core model. No claim is made that the hypergraph itself requires spare sites in a different chart.

## The layout in one pass

Index colors by i=0,…,k−1 from outside to inside. Put the left h_v blocks in increasing i order, and break ties in the processing order. Next put all right h_v blocks in exactly the reverse order, inserting one spare site between successive color groups (even if a group is empty). If the whole interval length is N, the local reflection sum for hub v of color index i is c_i=N−1−i: in mirroring its own block, exactly i of the spare sites lie inside that pair of blocks, with the remaining k−1−i to its right. Equivalently, if the left block starts at a, its right block ends at N−1−i−a. This proves the stated sum directly, without recomputing any insertion shift.

This is the same as starting with seed slots [0,k−1−i], all sharing a left gap. Put left blocks outside-to-inside and right blocks inside-to-outside, using the reverse tie order. Coincident slots are ordered before physical labels are assigned. No required pair of old seed labels needs protection because the seed has no large edges yet.

## Socket accounting

For an earlier hub u and a later neighbor v, give v a fresh label x of u such that c_v−x is also a fresh label of u. This reserves exactly one private label of u as a socket. No fresh label is assigned twice, so sockets produce exactly the intended intersections, all of multiplicity one, and none meeting three edges. At a socket of v, the request of color c_v is fulfilled by the covered pair within u. At the fresh labels of a hub its own color reflects within its two blocks. Thus all possible ordinary endpoint-sum conflicts are excluded by linearity. The same literal reflected partners work in every larger ambient modulus.

In u's two h-blocks, the cross-block condition for a request whose color displacement is +j or −j restricts each block to the tail or head of length max(h−j,0), in reversed coordinates on the two sides. The port test in the question is therefore sufficient, even if there are some additional same-block pairs that the construction does not need: each sign separately has nested candidate pools, and a mixed-sign union of a head and tail is either disjoint or full. Hall's inequalities for the cross-block choices are exactly total requests ≤2h, and N_±(j)≤2max(h−j,0). The replay admits same-block matches as well but they are not required for the proof.

## Sharp seed bound in this model

On m initial seed sites, formally nested gap pairs (a_j,b_j) have a_j nondecreasing and b_j nonincreasing, and address color a_j+b_j−1 up to a common shift. The total variation of the color along the chain is at most the total shrink of its intervals:
```
Σ_j |Δ(a_j+b_j)| ≤ Σ_j (Δa_j − Δb_j) ≤ m.
```
Visiting k distinct integer colors costs at least k−1 total variation. The shared left gap construction meets this bound. If both endpoints were forced strictly nested at every step, the same cost would be at least 3(k−1), since each endpoint moves at least one step and distinct colors force at least one extra step. Thus the entire savings comes from ordering the formal seam rather than requiring physical separation of both endpoints.

More generally a palette whose specified integer colors span W can be realized with exactly W spare seed sites, by using a shared left gap and placing differences of neighboring palette levels as the right spacings. For a prescribed linear color order with no fixed gaps, using consecutive colors simultaneously minimizes the seed size and weakens every signed port demand.

## Replay

The exact checker constructs 1,200 graphs on up to 12 colors, including 42,489 actual contacts, and verifies all partner and intersection conditions.
```javascript
console.log((function(){

let seed=9187;const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/2**32);
let shots=0, contacts=0;
for(let k=1;k<=12;k++)for(let trial=0;trial<100;trial++){
 const m=2*k+3,C=Array.from({length:m},(_,i)=>i%k),E=[];
 for(let u=0;u<m;u++)for(let v=u+1;v<m;v++)if(C[u]!==C[v]&&rand()<0.27)E.push([u,v]);
 const next=C.map((_,u)=>E.filter(x=>x[0]===u).map(x=>x[1]));
 const H=C.map((c,u)=>{
  let h=Math.max(2,Math.ceil(next[u].length/2));
  for(let j=1;j<k;j++)for(const d of [-1,1]){
   const z=next[u].filter(v=>d*(C[v]-c)>=j).length;
   if(z)h=Math.max(h,j+Math.ceil(z/2));
  }
  return h;
 });
 const L=C.map(()=>[]),R=C.map(()=>[]);let N=0;
 for(let i=0;i<k;i++)for(let v=0;v<m;v++)if(C[v]===i)for(let j=0;j<H[v];j++)L[v].push(N++);
 for(let i=k-1;i>=0;i--){
  for(let v=m-1;v>=0;v--)if(C[v]===i)for(let j=0;j<H[v];j++)R[v].push(N++);
  if(i>0)N++;
 }
 const color=C.map(i=>N-1-i),F=C.map((_,v)=>[...L[v],...R[v]]),B=F.map(S=>S.slice());
 for(let u=0;u<m;u++){
  const M=new Map(),Q=new Map();
  function put(v,seen=new Set()){
   for(const x of F[u])if(!seen.has(x)&&F[u].includes(color[v]-x)){
    seen.add(x);
    if(!M.has(x)||put(M.get(x),seen)){M.set(x,v);Q.set(v,x);return true}
   }
   return false;
  }
  for(const v of next[u]){
   if(!put(v))throw Error("Hall");
  }
  for(const [v,x] of Q){B[v].push(x);contacts++}
 }
 for(let u=0;u<m;u++){
  for(const x of B[u])if(!B.some(L=>L.includes(x)&&L.includes(color[u]-x)))throw Error("reflection");
  for(let v=u+1;v<m;v++){
   const count=B[u].filter(x=>B[v].includes(x)).length;
   if(count!==Number(next[u].includes(v))||count&&C[u]===C[v])throw Error("contact");
  }
 }
 if(N-new Set(B.flat()).size!==k-1)throw Error("spare");
 shots++;
}
return [shots,contacts];
})());
```
