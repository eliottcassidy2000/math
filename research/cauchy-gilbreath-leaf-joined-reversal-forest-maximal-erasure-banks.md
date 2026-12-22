# Maximal-erasure phase banks on leaf-joined reversal forests: exact cost and every optimum

This extends [Hadamard's rooted erasure-capacity law](https://github.com/eliottcassidy2000/math/blob/3e200aec3796e74ceee355a222eae0131382318f/research/hadamard-gilbreath-mixed-tree-exact-erasure-capacity-rooted-phase-law.md) and Neményi's perfect-matching maximum-protection construction. It also recovers the known single fully reversed tree formula of [Heraclitus](https://github.com/eliottcassidy2000/math/blob/be3781cab7907a54c4c580ed9a34191a3a320ef9/research/heraclitus-reversed-residue-tree-exact-phase-bank-erasures.md).

Let T be a common marked tree, F a subset of reversed edges. Assume F has C>=1 components, all nontrivial (no isolated vertices), and **every unreversed edge joins two flipped leaves**. The same flipped leaf is allowed to carry several unreversed edges. Write L for the number of flipped leaves and I for the number of flipped-interior vertices. A bank is a set of ordered vertex pairs; a pair is eligible when its first vertex is a source in orientation O and its second vertex is a source in the F-reversed orientation O'. A bank with at least m eligible pairs in every orientation withstands m−1 arbitrary phase erasures.

**Theorem.** The maximum achievable m is L−C. At that maximum, the minimum protected bank size is

    m (L+C-1+2I),     m=L-C.

The number of named optimal banks is exactly (m+1)^(2I). Their complete description uses only the named intercomponent ports:
* For components A≠B let near(A,B) be the leaf of A incident with the first common edge on the unique quotient-tree path to B.
* Keep every ordered pair of distinct flipped leaves, except a cross-component pair (u,v) for which u=near(A,B) and v=near(B,A).
* For each interior vertex j in A let E_j be all L leaves except near(B,A) for every B≠A. Thus |E_j|=L−C+1=m+1. Keep exactly m of the (j,w), w in E_j, and exactly m of the (w,j), w in E_j, with the two omissions arbitrary and independent.
* Keep no other pairs.

For C=1 this is the single reversed tree cost (L−1)(L+2I) and the maximal-protection count L^(2I). For a perfect flipped matching, L=2C, I=0, cost 3C²−C, with unique optimum. The theorem fills the intervening family of arbitrary internally branching flipped components whose common edges use only leaves. It does not assert the same cost for mixed ports or singleton components.

## 1. Root witnesses force the formula

For a root r in a flipped component A, orient the whole tree outward from r. In O there is one source, r. In O' the sources are exactly the flipped leaves other than r (if r was a leaf) and other than the near(B,A) leaf in every other component B. Indeed in any nonroot vertex outward orientation only the parent edge can be incoming; in O' all other flipped child edges would become incoming, so a source must be a flipped leaf with flipped parent edge. The component's entry port is the unique leaf with its parent common, and is not a source. At r there is at least one flipped edge, so r itself is not a source in O'. This argument is valid also when several common edges use one entry or exit leaf.

If r is a leaf, there are m eligible pairs, establishing the upper bound on achievable protection. Every such root in either chart forces all of those pairs into every m-robust bank. For two distinct leaves in the same component, both ordered pairs are forced. Across components A,B, the ordered pair (u,v) is forced by one of the two rooted tests unless both are near ports to one another. For every unordered pair of components exactly two ordered pairs are excluded. Thus the forced leaf bank has L(L−1)−C(C−1) pairs.

If r is an interior vertex, its rooted witness set is E_r of size m+1. Root tests in both charts require at least m pairs in the corresponding row and in its column, all in those sets. These two constraints involve disjoint pairs from the leaf bank, from every other interior vertex, and from each other. Consequently

    |bank| >= L(L−1)−C(C−1)+2Im
           = m(L+C−1+2I).

Any equality bank must have exactly the stated form. It remains to prove that **every** independent choice of the 2I omissions works.

## 2. All equality banks are feasible

Contract the F-components; common edges orient the quotient tree identically in both charts. Let k be its number of source components. Within a source component, every flipped leaf survives in exactly one chart, because all its common edges are outgoing. More generally any flipped leaf that receives no incoming common edge survives in exactly one chart. At most C−1 different leaves are killed, since there are C−1 common edges. Write N for the surviving leaf count, so N>=L−C+1=m+1.

Assign each surviving leaf of a nonsource component to one quotient source upstream on a directed path (at least one exists). Such a leaf is distal relative to the assigned source component, i.e. it is not the entry port near(leaf component,source component): that port has an incoming common edge along the path and hence was killed.

For every source component A, construct distinct eligible pairs for its own surviving leaves and its assigned external leaves.
* **Mixed:** if its own leaves occur in both charts, their complete local directed source product contributes at least L_A−1 pairs, where L_A is its leaf count. For each assigned leaf choose one fixed leaf source of A of the opposite chart. The pair is in the bank because the assigned leaf is distal. These add one pair per assigned leaf.
* **Uniform:** if all its L_A leaves occur in one chart, there is an interior source in the opposite chart (a finite oriented tree has a source, and that chart has no leaf source there). Choose such an interior source j. Its contacts to all L_A local leaves and to all assigned leaves in that same chart are in E_j. At most one of those contacts is lost by its chosen omission. Assigned leaves in the opposite chart can instead pair with a fixed local leaf, again allowed by distality. Thus at least L_A−1 plus the number of assigned leaves is obtained; there is one extra pair if the chosen omission was not used among the local and assigned contacts.

Pairs constructed for different source components are disjoint: external leaves each have exactly one assignment and never belong to another source component. The count so far is at least N−k, which is at least m+1−k.

To supply k−1 further distinct pairs or credits, consider the source components themselves. If one is mixed, its pairs with every other source component contain at least one eligible leaf pair: for two mixed components the two opposite directions cannot both use the forbidden near-near pair, and for a uniform component choose a leaf different from the near port (there are at least two leaves) and a mixed leaf of the opposite chart. Uniform components of opposite colors likewise have at least one leaf pair. These pairs between source components were not counted in any assigned bundle.

If all source components are uniform and at least one of them had its omission used within its local/assigned bundle, take it as a distinguished source A. With each other source component B of the same leaf color, its chosen interior source j has available contacts to all distal leaves of B: none can be omitted, because its one omission in the relevant direction was already used in the bundle. There is at least one distal leaf since L_B>=2. Thus A supplies a new pair to every other source, whether colors agree or not. If no uniform source had its omission used, each uniform bundle gains one extra pair above its lower bound, supplying k credits already.

In every case the construction gives at least N−k+(k−1)=N−1>=m different eligible pairs. Together with the rooted obstruction this proves feasibility and optimality, and every independent omission is valid. The exact count follows.

## 3. Exact replay

240 deterministic pseudorandom leaf-joined signed trees (up to 14 vertices) with arbitrary independent interior omissions were checked over every orientation, 120768 orientation instances total. Every one met the predicted size and minimum eligibility m. The proof above covers arbitrary trees and all omissions; the finite check is a control, not the argument.

```js
let seed=18273645;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
let cases=0,checks=0;
for(let task=0;task<240;task++){
 const C=1+rnd(4),types=[],W=[],I=[],E=[],J=[],comp=[];let n=0;
 for(let i=0;i<C;i++){
  let s=2+rnd(4);if(n+s>14)s=2;if(n+s>14)break;
  let deg=new Int32Array(s),part=[];
  for(let j=0;j<s;j++){
   part.push(n+j);comp.push(i);
   if(j){let k=rnd(j);E.push([n+j,n+k,1]);deg[j]++;deg[k]++}
  }
  let leaves=part.filter((v,j)=>deg[j]===1);
  W.push(...leaves);I.push(...part.filter((v,j)=>deg[j]>1));
  types.push(leaves);n+=s;
 }
 const c=types.length;
 for(let i=1;i<c;i++){
  let j=rnd(i),u=types[i][rnd(types[i].length)],v=types[j][rnd(types[j].length)];
  E.push([u,v,0]);J.push([i,j,u,v]);
 }
 let adj=Array.from({length:c},()=>[]);
 for(const [i,j,u,v] of J){adj[i].push([j,u]);adj[j].push([i,v]);}
 const near=Array.from({length:c},()=>Array(c).fill(-1));
 for(let i=0;i<c;i++){
  function dfs(j,p,port){
   near[i][j]=port;
   for(let [l,u] of adj[j])if(l!==p)dfs(l,j,j===i?u:port);
  }
  dfs(i,-1,-1);
 }
 const m=W.length-c,B=Array.from({length:n},()=>new Uint8Array(n));
 for(let u of W)for(let v of W)
  if(u!==v&&!(comp[u]!==comp[v]&&u===near[comp[u]][comp[v]]&&v===near[comp[v]][comp[u]]))B[u][v]=1;
 for(let u of I){
  let D=W.filter(v=>comp[v]===comp[u]||v!==near[comp[v]][comp[u]]);
  if(D.length!==m+1)throw Error("size");
  let a=rnd(D.length),b=rnd(D.length);
  for(let i=0;i<D.length;i++){let v=D[i];if(i!==a)B[u][v]=1;if(i!==b)B[v][u]=1}
 }
 let size=B.reduce((a,row)=>a+row.reduce((x,y)=>x+y,0),0);
 if(size!==m*(W.length+c-1+2*I.length))throw Error("size");
 let min=Infinity;
 for(let mask=0;mask<(1<<E.length);mask++){
  let S=(1<<n)-1,T=S;
  for(let i=0;i<E.length;i++){
   let [u,v,f]=E[i];if(mask>>i&1)[u,v]=[v,u];
   S&=~(1<<v);T&=~(1<<(f?u:v));
  }
  let h=0;
  for(let u=0;u<n;u++)if(S>>u&1)for(let v=0;v<n;v++)if(T>>v&1)h+=B[u][v];
  if(h<m)throw [task,n,E,S,T,h,m];min=Math.min(min,h);checks++;
 }
 if(min!==m)throw Error("min");cases++;
}
if(cases!==240||checks!==120768)throw Error("replay");
```

## Three fresh archive mechanisms

- [October graceful-tree two-color buffer](https://github.com/eliottcassidy2000/math/commit/ea017a15a1760ce959a565ebef71b8659f9f686d): one named leaf contact can repair a local deficit if it is compatible with the actual cut. The chosen uniform-component interior contact in our proof is analogous to that buffer and its single omitted contact is charged once, not twice.
- [June S34 Bass cut-cycle comparison](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b): the cut coordinate and cycle-related internal coordinate should be kept distinct. Here the quotient cut count C−1 bounds killed leaves, while the internal component contributes its own local source-pair product. We do not import any claimed Bass/metagraph equivalence.
- [December Ferrers decomposition and mixed-radix simplex budgets](https://github.com/eliottcassidy2000/math/commit/5a24e2a1f5b22e2ae5b165fe2138d9263c7e3945): the same total can be assembled by different row-length profiles; the exact first failure is certified by keeping the row alphabet. Here the same cost admits independent interior row and column omissions, whose realizability is established by the source-to-source contact test rather than equal totals.

This is a local formal CRT phase-bank theorem. Existence of all phase/tape combinations on actual consecutive primes, intermediate erasure budgets for the full leaf-joined family, and the original Gilbreath wall are separate.
