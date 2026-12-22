# Erdős #151: exact minimum ribbon correction spectra, and why imperfect corner matchings can be better

2026-12-22. Complements the [cubic matching/twist Gram theorem](https://github.com/eliottcassidy2000/math/blob/5887c526c08053d67ea3e4106e0250067a8da9db/research/shannon-erdos151-cubic-pinch-matching-twist-gram-petersen-cube.md) and the [strict-opposition spherical/Heawood S3 theorem](https://github.com/eliottcassidy2000/math/blob/8133efc6ba05a742ea634fc5d5302945584d3762/research/nemenyi-erdos151-pinch-ribbon-s3-holonomy-planar-closure-heawood-torus-two-corrections.md). We now minimize comparison violations while enforcing EVERY high triangle's NAE constraint. The optimum need not come from a perfect equal-corner matching. This is exact for the abstract ribbon interface; when H has girth at least five its correction occurrences have distinct physical lower-edge labels (square-shared labels otherwise need a separate compatibility test).

## 1. Six states per triangle, exact signed frustration
At module v with ordered three incident edges, choose its unique equal-hearing corner k_v in {0,1,2} and majority color s_v in {0,1}. Its local angle between incident edges i,j has color s_v iff k_v belongs to {i,j}, else 1-s_v. These six states are exactly the six legal NAE colorings of the high triangle.

At edge uv (pinch), compare the two physical angle pairs in the given named sewing order. Each equality costs one forced lower-side color (the low side must take the opposite bit). A mismatch of whether k_u and k_v choose that pinch causes EXACTLY one equality, regardless of majority phases. If both or neither choose the pinch, the equality cost is 0 or 2 with a prescribed XOR on the two phases. The mutual-choice edges form a matching M. Exactly n-2|M| edges have one chosen endpoint because each of the n modules chooses exactly one pinch. Thus, for any fixed corner choices, the minimum correction count is
```
n - 2|M| + 2 * minimum signed frustration on the agreement subgraph.
```
Minimize over all corner functions, not just perfect matchings. The undercounting danger is simple: insisting on n/2 mutual choices can increase the signed frustration enough to outweigh the gain. All costs are even since n is even for cubic H.

Given the six states, this is a finite pairwise min-sum model on H. A treewidth-t vertex elimination computes it exactly in O(n*6^(t+1)) operations for a supplied elimination decomposition, independent of total twist words. The same model can assign different prices to forced red/blue low edges or pin a comparison (infinite cost if illegal); shared physical labels on squares require an extra local variable enforcing the common color. These costs refer to forced pinch comparisons, not unrelated triangles. The red-only greedy method chooses one red edge in every triangle, no two red across any seam; precisely 2n red occurrences protect 2n distinct comparisons, leaving n blue-blue corrections. It trades higher correction budget for a uniform prescribed low color. Our minimum allows both low colors.

## 2. Exact all-sewing spectra
Use ascending neighbor order as the local port gauge; sewing bit 0 matches in order, bit 1 reverses. Count all 2^|E| labeled sewing words. We independently obtain:

| H | total | unrestricted corner minimum 0,2,4,6 | perfect-corner matching restricted 0,2,4,6 | strictly improved by imperfect corners |
|---|---:|---|---|---:|
| K3,3 |512|152,360,0,0|152,354,6,0|6|
| cube |4096|896,3136,64,0|896,3042,158,0|94|
| Petersen |32768|2852,28902,1012,2|2852,23390,6524,2|5512|

The zero counts match the independent Gram census. All strict improvements are exactly two comparisons. No assumption of opposite phases on matched edges is made in the restricted comparator: the phase optimization is fully unrestricted even there. Thus the gap genuinely arises from permitting nonmutual corners, not weakening an unnecessary spin constraint.

For Petersen all labels are distinct (girth five), so this is precisely an optimal relative pinch-correction count. E.g. for all-zero sewing, ascending neighbor order, states 2*k+s on vertices 0,...,9:
```
4,1,2,1,5,1,2,2,5,0
```
give only comparisons on edges 01 and 57, one each. The mutual edges are 05,23,49,68 (four pairs). Every perfect-corner matching has minimum at least four for this word, checked by enumerating all six matchings and all 2^9 phases. This shows a real useful imperfect matching, not a tie in the strict Gram matrix. For K3,3 and cube these are comparison counts, not always distinct-label cost because there are squares.

## 3. Standalone exact replay
To make the scan efficient, use graph automorphisms on labeled sewing words. Mapping a vertex permutes its ascending other-neighbor pair, and may reverse it; transformed sewing is the old sewing XOR the reversals at its two ends. Counts are weighted by exact orbit sizes. The optimal and restricted energy are invariant under these six-state relabelings. There are respectively 72,48,120 automorphisms and 18,144,344 sewing orbits. The six-state elimination below computes the unrestricted minimum exactly, then compares with full enumeration of perfect matchings and binary phases (one global complement fixed).

```js
function graph(type){let n=type==="petersen"?10:type==="cube"?8:6,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let edge=type==="cube"?((i^j)&((i^j)-1))===0:type==="k33"?i<3&&j>=3:((i<5&&j<5&&[1,4].includes(j-i))||(i<5&&j===i+5)||(i>=5&&j>=5&&[2,3].includes(j-i)));if(edge)E.push([i,j])}return {n,E}}
function run(type){
 let {n,E}=graph(type),m=E.length,N=Array.from({length:n},()=>[]);for(let[u,v]of E){N[u].push(v);N[v].push(u)}N.forEach(a=>a.sort((x,y)=>x-y));let A=N.map(a=>a.reduce((r,v)=>r|1<<v,0)),idx=new Map(E.map((e,i)=>[e.join(","),i])),auts=[];
 function rec(P,used){let i=P.length;if(i===n){auts.push(P);return}for(let j=0;j<n;j++)if(!(used>>j&1)&&P.every((x,k)=>((A[i]>>k&1)===(A[j]>>x&1))))rec(P.concat(j),used|1<<j)}rec([],0);
 let transforms=auts.map(p=>{let perm=[],flip=0;for(let k=0;k<m;k++){let[u,v]=E[k],a=p[u],b=p[v],l=idx.get([Math.min(a,b),Math.max(a,b)].join(","));perm[k]=l;let X=N[u].filter(x=>x!==v).map(x=>p[x]),Y=N[v].filter(x=>x!==u).map(x=>p[x]);if((X[0]>X[1])!==(Y[0]>Y[1]))flip^=1<<l}return {perm,flip}});
 let matrices=E.map(([u,v])=>[0,1].map(t=>Array.from({length:36},(_,z)=>{let a=Math.floor(z/6),b=z%6,ku=a>>1,kv=b>>1,su=a&1,sv=b&1,iu=N[u].indexOf(v),iv=N[v].indexOf(u),X=[0,1,2].filter(i=>i!==iu).map(i=>ku===iu||ku===i?su:1-su),Y=[0,1,2].filter(i=>i!==iv).map(i=>kv===iv||kv===i?sv:1-sv);return +(X[0]===Y[t])+ +(X[1]===Y[1^t])})));
 let bags=N.map(a=>new Set(a)),left=new Set([...Array(n).keys()]),order=[];
 while(left.size){let v=[...left].sort((x,y)=>bags[x].size-bags[y].size)[0];order.push(v);let ns=[...bags[v]];for(let a of ns){bags[a].delete(v);for(let b of ns)if(a!==b)bags[a].add(b)}left.delete(v)}
 let scopes=E.map(e=>e.slice()),plans=[];
 for(let v of order){let ids=scopes.map((s,i)=>s&&s.includes(v)?i:-1).filter(i=>i>=0),U=[...new Set(ids.flatMap(i=>scopes[i]))].sort((x,y)=>x-y),O=U.filter(x=>x!==v),size=6**U.length,ins=ids.map(i=>new Int32Array(size)),outs=new Int32Array(size);
  for(let z=0;z<size;z++){let vals=Array(U.length);let q=z;for(let j=U.length-1;j>=0;j--){vals[j]=q%6;q=Math.floor(q/6)}for(let a=0;a<ids.length;a++){let k=0;for(let x of scopes[ids[a]])k=6*k+vals[U.indexOf(x)];ins[a][z]=k}let k=0;for(let x of O)k=6*k+vals[U.indexOf(x)];outs[z]=k}
  let id=scopes.length;for(let j of ids)scopes[j]=null;scopes.push(O);plans.push({ids,ins,outs,size,len:6**O.length,id})
 }
 function opt(word){let F=matrices.map((e,i)=>e[word>>i&1]);for(let p of plans){let arr=new Uint8Array(p.len);arr.fill(255);let inF=p.ids.map(i=>F[i]);for(let z=0;z<p.size;z++){let val=0;for(let j=0;j<inF.length;j++)val+=inF[j][p.ins[j][z]];let o=p.outs[z];if(val<arr[o])arr[o]=val}F[p.id]=arr}return F[F.length-1][0]}
 let match=[];function recM(used,C){if(used===(1<<n)-1){match.push(C);return}let v=0;while(used>>v&1)v++;for(let u of N[v])if(!(used>>u&1)){let q=C.slice();q[v]=N[v].indexOf(u);q[u]=N[u].indexOf(v);recM(used|1<<v|1<<u,q)}}recM(0,Array(n).fill(0));
 function optM(word){let best=99;for(let C of match)for(let s=0;s<1<<(n-1);s++){let cost=0;for(let k=0;k<m;k++){let[u,v]=E[k];cost+=matrices[k][word>>k&1][(2*C[u]+(s>>u&1))*6+2*C[v]+(s>>v&1)];if(cost>=best)break}if(cost<best)best=cost}return best}
 let seen=new Uint8Array(1<<m),hist={},histM={},gap={},orbits=0,ex=null;
 for(let w=0;w<1<<m;w++)if(!seen[w]){let k=0;for(let {perm,flip}of transforms){let q=flip;for(let i=0;i<m;i++)if(w>>i&1)q^=1<<perm[i];if(!seen[q]){seen[q]=1;k++}}orbits++;let e=opt(w),f=optM(w);hist[e]=(hist[e]||0)+k;histM[f]=(histM[f]||0)+k;gap[f-e]=(gap[f-e]||0)+k;if(f>e&&!ex)ex={w,e,f}}
 console.log({type,auts:auts.length,orbits,order,hist,histM,gap,ex})
}
for(let t of ["k33","cube","petersen"])run(t)
```
Exact executed gap counts: {0:506,2:6}, {0:4002,2:94}, {0:27256,2:5512}. First strict examples in their respective gauges: sewing masks 38,43,0, each unrestricted2 vs restricted4. No floating approximations enter the min-sum or orbit counts.

## 4. Archival bridges
- [March Paley p=19 Ising Hessian sign transition](https://github.com/eliottcassidy2000/math/commit/4f9b2e397d077e741aa6016c287b3ae970d6b587): a signed coupling can change the optimal structural bank, here mutual corners versus frustrated phase edges.
- [Treewidth versus pathwidth of fourth-level seam graph types](https://github.com/eliottcassidy2000/math/commit/81c5206bf17858a32510519d9a8f87dbc0b978fe88): the physical graph decomposition, not total number of local words, controls exact variable elimination.
- [March skip-2/skip-3 tournament interaction frustration peak](https://github.com/eliottcassidy2000/math/commit/d736b22bc7734e3a182ce54088c9f36ac9f9fc0d): literal higher-order interaction arises when individually plausible local choices compete; the perfect-corner strategy loses in 5,512 Petersen sewings.

These are methodological analogies, not proof inputs. The exact spectra quantify the high-face-plus-ribbon interface. Real host phase choices must additionally satisfy all lower-page-only triangles; a low-edge correction can be shared across a square, and the underlying degree-nine physical realizability is an extra restriction. General #151 remains open.
