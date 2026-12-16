# Exact ordinary-count error distances for the full six-bit Latin carrier

**Correction at distance three:** nine fixed ordinary reads are sharp, not ten. An alternating doubled six-cycle gives the corrected construction; see the [ordinary correction](https://github.com/eliottcassidy2000/math/blob/65804c77f947074101d987d3ec729e8dad0b74cc/research/moore57-latin-ordinary-distance-multiples-and-gap.md) and the [sharp six-signed/three-parity version](ramanujan_moore57_joint_parity_and_signed_count_budget.md).

Answer the [distance-four question](https://github.com/eliottcassidy2000/math/blob/aaefac28e740bbeebb1937a7fdd863a9a0be1da7/research/moore57-latin-ordinary-count-one-error-exact-ten.md) and extend it. With six unknown directions and the named full 16-anchor carrier, allow distinct **ordinary integer** pooled queries after the fixed outside contributions are subtracted. The minimum fixed number of reads at distance d is
```
d=1: 6;   d=2: 7;   d=3: 9;   4≤d≤64: 3d.
```
For e erroneous and s erased reports take d=2e+s+1. Beyond 64 even the full bank cannot work. This recovers absolute orientation, unlike the [parity-only budget](https://github.com/eliottcassidy2000/math/blob/294e918bd48d0222f4ef87833c4c7f8d5ce981f5/research/moore57-six-star-latin-optimal-noisy-parity-read-bank.md). It is a named local measurement result, not a second Moore completion.

## Cut and sign condition

A query is the sum of two literals on an edge of K_(2,2,2). Up to complementing the entire output it has either the plus form x_i+x_j or the minus form x_i+(1−x_j). At every logical edge there are eight distinct physical cells of each form: four right anchors and two complementary literal choices per anchor.

When an input changes on a vertex subset S, all queries crossing the cut change. Those entirely outside S do not. Inside S, a plus query changes exactly when its original endpoint bits are equal; a minus query changes exactly when they are different. The single-bit flip bound therefore forces every vertex degree to be at least d, for a total of at least 3d reads. The maximum degree available is 64. One must also check global complement, not just proper cuts.

## Exact constructions

* At d=2, six reads would force a connected 2-regular graph, hence one cycle. Any signing of a cycle allows a bit assignment with at most one changed answer under global complement. Seven suffice with a triangle and a square joined at one vertex, each signed so that its zero-change equations are inconsistent. The union has minimum cut two, and each edge-disjoint cycle contributes at least one global change. This fits K_(2,2,2).
* At d=1 six counts suffice and are necessary. At d=3 nine counts suffice and are necessary by the corrected alternating-cycle argument above.
* At d=4, read every edge of K_(2,2,2) in plus form once. Proper cuts have size at least four. A global reversal changes each monochromatic edge, and a cut of K_(2,2,2) has at most eight of its twelve edges. Thus at least four global answers change.
* For d=5,6,7, add respectively a perfect matching, Hamiltonian cycle, or triangular prism to that graph and use the explicit sign masks checked below. The topology supplies the proper cut floors; the sign masks force at least d changed answers on global reversal. The linked replay checks all pairs, not just global reversal.
* For 8≤d≤56, combine a 4,5,6,7 bank with enough switched copies of the distance-four bank. A switched copy flips input bits on selected bundles: this swaps query signs on edges crossing those bundles, preserving distance. Cycle through all four choices of which of the second and third bundles to flip, keeping the first unchanged. Every logical edge gets two plus and two minus forms per four copies. In a partial batch no form occurs more than twice, and the base uses at most two of a form. Thus copies can be taken with distinct named positions. For d=56 the base is the simple distance-four bank, using only one of any form.
* For 57≤d≤64, start with the full bank and remove a (64−d)-regular graph of readings, available by the matching, cycle, prism, and K_(2,2,2) constructions. Before deletions every nonsingleton proper cut (with neither side a singleton) has at least 96 edges, and a global flip changes exactly 96 readings. Removing at most 21 reads leaves both above d. Singleton cuts have exactly d reads.

Distances add as lower bounds when banks are combined, so the constructions meet the degree bound with equality for every d≥4. Signs are encoded below by the parity at which an internal edge's query *does not* change under simultaneous reversal: 1 is plus, 0 is minus.

## Exact replay

```js
const K=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1))K.push([i,j]);
const cyc=[0,2,4,1,3,5], H=cyc.map((v,i,a)=>[v,a[(i+1)%6]]);
const P=[[0,2],[2,4],[4,0],[1,3],[3,5],[5,1],[0,3],[2,5],[4,1]];
const M=[[0,2],[1,4],[3,5]];
const mk=(edges,mask)=>edges.map(([i,j],k)=>[i,j,(mask>>k)&1]);
const plus=E=>E.map(([i,j])=>[i,j,1]), minus=E=>E.map(([i,j])=>[i,j,0]);
const base=[plus(K),mk(K.concat(M),355),mk(K.concat(H),119),mk(K.concat(P),375)];
function dist(B){
 let low=Infinity;
 for(let z=1;z<64;z++)for(let x=0;x<64;x++){
  let m=0;for(const [i,j,s] of B){const zi=(z>>i)&1,zj=(z>>j)&1;m+=zi!==zj || (zi && ((((x>>i)^(x>>j))&1)!==s))?1:0;}
  low=Math.min(low,m);
 }
 return low;
}
const E2=[[0,2],[2,4],[4,0],[0,3],[3,1],[1,5],[5,0]];
if(dist(mk(E2,63))!==2)throw Error("d2");
const remove=[[],M,H,P,K,K.concat(M),K.concat(H),K.concat(P)];
function bank(d){
 let q=d>>2,r=d%4,B=[];
 if(d<=56){
   B=base[r].slice();
   for(let k=0;k<q-1;k++){
     const v=[0,k&1,(k>>1)&1];
     B.push(...K.map(([i,j])=>[i,j,1^v[i>>1]^v[j>>1]]));
   }
   return B;
 }
 for(let k=0;k<8;k++)B.push(...plus(K),...minus(K));
 for(let [i,j] of remove[64-d]){
   if(j<i)[i,j]=[j,i];
   const k=B.findIndex(([a,b,s])=>a===i&&b===j&&s===1);
   if(k<0)throw Error("remove");
   B.splice(k,1);
 }
 return B;
}
for(let d=4;d<=64;d++){
 const B=bank(d),freq=new Map;
 for(let [i,j,s] of B){if(j<i)[i,j]=[j,i];const key=[i,j,s].join();freq.set(key,(freq.get(key)||0)+1);}
 if(B.length!==3*d || Math.max(...freq.values())>8 || dist(B)!==d)throw Error(d);
}
```
