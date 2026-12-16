# Three later witnesses are necessary and sufficient for two-source earlier reads

For paired fourth-bit experiments in a dyadic frozen board of width P≥16, suppose every earlier mask must have just two sources and count the number of **distinct later gates** (each may be reused). At the all-positive reference the exact minimum is **three**, versus [one when arbitrary earlier masks are allowed](https://github.com/eliottcassidy2000/math/blob/df22fb406d80215bc29c9d0b0544a45bd39a33d5/research/gilbreath-fourth-bit-sharp-reusable-later-witnesses.md). The same minimum holds at the three-quarter blind reference (3P/4−1,0). This refines the [two-source full-span theorem](https://github.com/eliottcassidy2000/math/blob/f65a2bda8cbea01afa85cc2fe5fe6d17ea5e4d34/research/gilbreath-arbitrary-single-negative-full-mixed-quotient-two-source.md) by pricing reused witnesses rather than separate experiment pairs.

Write H=P/2. An earlier edge i—(i+u) requires u a power of two, i&u≠0, and a later active (w,j) with w>u and i−j a submask of w−u. Connectivity of the resulting graph is equivalent to full even-interior rank.

## Three suffice

Choose (H+1,1), its reflection (H+1,H−3), and (P−5,2). They all have unsigned valuation one and remain active at the blind reference. In the first two, the reference's height difference is even and the later index is odd. The third is not strictly below the reference for P≥16.

The first witness covers exactly two nontrivial components on sites 1,…,H+2: {1,2,4} and its complement in that interval. Indeed u=1 gives edges at i=1,H+1; u=2 gives those at i≡2,3 mod 4 up to H−1. For u=4·2^s, the sources are i=4x+1 or 4x+2, where x&2^s≠0 and x+2^s≤H/4. In each residue strand, from any x>0 repeatedly add its least set bit until H/4 is reached. The u=1 edge at H+1 joins the two strands; the u=2 edges attach the remaining sources other than the isolated triple near the left edge. Reflection joins their large components by overlap and leaves just the two boundary triples. The third witness includes edge 4—8 because (4−2)=2 is a submask of P−9, and supplies its reflected edge since (P−5,2) is fixed by reflection. Thus the two boundary triples attach to the large component.

## Two cannot suffice

To touch source 1 an active positive later witness must have j=1 and w≡1 mod 4. To touch P−2 the witness must be a reflection of this pattern. If both available witnesses are of these endpoint types, the triple {1,2,4} cannot attach: its only outward edges are 3—4 and 4—8. An endpoint-type witness on the left permits u=1 only at i≡1 mod 4, and permits u≥4 only at i≡1,2 mod 4. These residue restrictions are invariant under reflection of the edge, so they rule out both outward edges for both endpoint types.

The only single later witness that touches both ends is (P−3,1), obtained by equating the two reflected columns. Suppose it is one of the two selected gates. It leaves both boundary triples unattached. The other witness must touch an outward edge of each triple, so its column is at most 4 and its reflected column is at most 4. Hence n=P−1−w≤8. Checking the one-carry and bridge tests in this fixed box leaves only (n,j)=(4,2),(5,2),(5,3),(8,4). The first leaves {1,2,4,8} a component (check the incident edges at 8); the second leaves 7 isolated, the third its reflection. The last leaves H−1 isolated for P≥64: all its candidate edges start at H−1; for u=1,2,4 the bridge fails modulo 16, for u=8 it fails on bit 16, and for u≥16 it fails on bit 8. At P=16,32 the same pair is disconnected by direct replay.

At the blind reference, endpoint-type active witnesses are unchanged: on the left the relevant height differences are even, and on the right the index of a possible endpoint witness is P−2−w, too large for the Lucas path to a reference below P−2. For P≥32 all second-witness candidates with n≤8 lie at or above the reference, so those tests are unchanged too. At P=16 exhaust the finite case. This proves the same lower bound at that reference.

## Replay

```js
function reuse(P,G){
 let B=Array.from({length:P},(_,i)=>i),edges=[];const root=x=>{for(;B[x]!==x;x=B[x]);return x;};
 for(let u=1;u<P;u*=2)for(let i=1;i<P-1-u;i++)if(u&i&&G.some(([w,j])=>w>u&&i>=j&&((i-j)&(w-u))===i-j)){B[root(i)]=root(i+u);edges.push([i,i+u]);}
 let co={};for(let i=1;i<P-1;i++){let t=root(i);(co[t]??=[]).push(i);}return {co:Object.values(co),edges};
}
const pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;};
function ok(P,w,j,v){
 const n=P-1-w,b=pc(j)+pc(n-j)-pc(n),t=v-w;
 return b>0&&((b===1)!==(t>0&&(j&t)===j));
}
for(let P of [16,32,64,128,256,512,1024,2048]){
 const H=P/2,G=[[H+1,1],[H+1,H-3],[P-5,2]],tip=[P-3,1];
 for(let v of [0,3*P/4-1]){
  if(!G.every(([w,j])=>ok(P,w,j,v))||reuse(P,G).co.length!==1)throw Error("upper");
  const candidates=[];
  for(let n=2;n<=8;n++)for(let j=1;j<n;j++){
   const w=P-1-n;if(!ok(P,w,j,v))continue;const E=reuse(P,[[w,j]]).edges;
   if(E.some(([a,b])=>a===3&&b===4||a===4&&b===8)&&
      E.some(([a,b])=>a===P-5&&b===P-4||a===P-9&&b===P-5)){
     candidates.push([n,j]);if(reuse(P,[tip,[w,j]]).co.length===1)throw Error("lower");
   }
  }
  console.log(P,v,candidates);
 }
}
```

This counts later gates in separate paired experiments, not simultaneous toggling settings, fault distance, or realizability on actual prime gaps.
