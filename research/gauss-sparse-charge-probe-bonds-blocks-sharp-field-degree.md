# Sparse charge probes are controlled by bonds, not arbitrary cuts

Extends [Hadamard's sharp charge column for complete tournaments](./tournament-spanning-dummy-sharp-frobenius-field-degree.md) to connected sparse underlying graphs G. The oriented incidence columns are unchanged and h has total charge zero. A bond means a cut whose two shores induce connected subgraphs. Then h detects every disconnected support if and only if its sum is nonzero on every bond shore.

Indeed a zero-charge bond gives two connected components with rank unchanged. Conversely if a disconnected support has no rank change then each component has charge zero. Contract those components in the connected host, choose a spanning tree of the resulting connected graph, and take one leaf as a shore. Its complement is connected via the remaining spanning tree; before contracting both induced shores are connected and have charge zero. Thus a failed support always has a bond witness.

## Exact block reduction

For each biconnected block B (including bridges) and each v in B, attach to v all graph vertices whose path in the block-cut tree first meets B at v. Sum the original charges on each attached region to get the effective charge h_B(v). A bond crosses edges in exactly one block: if a cut crossed edges in two different blocks, their shared path in the block-cut tree contains a separating articulation, so the shore not containing it cannot be connected while meeting both blocks. Inside its unique block each shore is connected, and conversely any block bond extends to a host bond by assigning each attached region to its attachment vertex. Thus the required charge conditions are exactly the bond tests on each effective h_B.

The sharp field degree for the host is the maximum of the sharp degrees of its blocks. Necessity follows by restricting effective charges. For sufficiency take successful charges h_B on each block over a common F_(p^d) with d the maximum. A successful charge originally over smaller degree embeds as an additive F_p vector space; a field embedding is neither needed nor generally possible. Add the h_B vectors at each articulation. When one sums off-block contributions to find the effective charge at any block vertex, each off-block signed vector is wholly contained in one attached region and sums to zero there. Thus the marking is compatible across every articulation, without accidental cancellation at a tested cut.

## Three exact examples

* A bridge needs just one nonzero transport and has degree one. Hence every tree has degree one, regardless of size.
* On a cycle of length v, bond shores are exactly the nonempty proper cyclic intervals. Choose origin and accumulate the charges to get v prefix labels. Two labels coincide iff some proper interval has zero sum. All v labels must be distinct, and any v distinct field elements give charges by consecutive differences including the return. The sharp degree is ceil(log_p v).
* For K_(2,b) with b≥2, a bond is either a singleton leaf (or its complement) or separates the two poles, with an arbitrary leaf subset S on the first pole's side. Thus the leaf charges must be nonzero, and their subset-sum set must avoid the negative of the first pole charge. In F_p a bank of b nonzero charges has at least min(p,b+1) distinct subset sums: adding a nonzero translate of a proper set enlarges it (otherwise invariance under a generator would make it full). Thus degree one is possible exactly when b≤p−2, attained by taking all leaf charges equal and choosing a missing value. In degree two put every leaf charge on one coordinate line and the pole charge outside that line. This gives the sharp dichotomy. As a check K_(2,2) is the four-cycle and the formulas coincide for every p.

These field degrees are exact marked finite tests. They do not give an arithmetic shtuka or a common scalar threshold law. Archive connections: Moore odd cycles use consecutive two-edge cuts instead of arbitrary partitions; the rooted transport atlas threads charge through articulation points; the rank-versus-named-overlap distinction explains why an additive injection is the right comparison rather than a field embedding.

## Petersen: exact characteristic-two degree 5

Label the outer pentagon 0,…,4 and the inner star 5,…,9; root at 9. There are 191 bonds after taking the shore without the root. The sharp degree over characteristic two is **five**, not nine as for the complete host. With binary vector coordinates the nine nonroot charges
\[
[1,2,1,4,8,4,1,11,16]
\]
work, and the root has charge 16, the XOR of the nine. (The integer encodings are bits, so the displayed addition is XOR.)

For the lower bound induct on the named vertex order. Under simultaneous GL(d,2), each next charge which is independent of all earlier charges can be put at the next unit basis vector. Dependent charges can be any nonzero combination already in the span. This normalization never affects whether a bond sums to zero. As soon as a bond's last named bit is assigned, reject it if its sum is zero. At d=4 the resulting exhaustive tree has only 393 visited nodes and no assignment. Here is a replay (the computed root charge may also be obtained directly from the displayed list).

```js
const G=Array(10).fill(0);
const edge=(i,j)=>{G[i]|=1<<j; G[j]|=1<<i;};
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i,i+5);edge(i+5,5+(i+2)%5);}
function connected(mask){
  let q=mask&-mask,s=q;
  while(q){let u=q&-q;q^=u;let a=G[31-Math.clz32(u)]&mask&~s;s|=a;q|=a;}
  return s===mask;
}
const B=Array.from({length:9},()=>[]);
for(let mask=1;mask<512;mask++)
  if(connected(mask)&&connected(1023^mask))B[31-Math.clz32(mask)].push(mask);
function search(d){
  let nodes=0;const x=[],s=new Uint16Array(512);
  function walk(i,rank){
    nodes++;if(i===9)return x.slice();
    for(let v=1;v<=Math.min((1<<d)-1,1<<rank);v++){
      let a=1<<i;for(let j=0;j<a;j++)s[j+a]=s[j]^v;
      if(B[i].some(j=>s[j]===0))continue;
      x[i]=v;let y=walk(i+1,rank+Number(v===(1<<rank)));if(y)return y;
    }
    return null;
  }
  const x0=walk(0,0);return {x0,nodes};
}
const lo=search(4),hi=search(5);
if(B.flat().length!==191||lo.x0!==null||lo.nodes!==393
   ||String(hi.x0)!=="1,2,1,4,8,4,1,11,16")throw Error("certificate");
```
