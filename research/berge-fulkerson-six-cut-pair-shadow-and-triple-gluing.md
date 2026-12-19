# Three-port intersections recover a Berge–Fulkerson boundary; pairs fail at six ports

The [pinned Berge–Fulkerson problem](https://conjectures.io/problems/fulloldproblemscatalog-bergefulkerson-conjecture) asks for six perfect matchings covering every edge twice in every finite bridgeless cubic multigraph. The archive's [small-cut extension question](https://github.com/eliottcassidy2000/math/blob/18bc2ef16618fc93589d3f0abef4201bff41f17e/07-reflections/beyond-3-coloring.md) asks what kind of boundary information survives gluing. The [Máčajová–Mazzuoccolo reduction](https://iris.univr.it/retrieve/e14ff6e5-5cce-0209-e053-6605fe0ad24c/macajova_mazzuoccolo_r.pdf) settles reductions through cyclic four-edge cuts; the test here concerns **compatibility of already chosen partial covers**, not existence of a cover at a cut.

## Triple intersections are an exact readout

A partial cover of a cubic fragment consists of six labeled matchings, each meeting each internal vertex exactly once, including the option of using a port at that vertex. Each edge and port is in two matchings. For every fixed port i let S_i be the two-element set of matching labels that use it. Gluing two chosen covers across named ports works up to a permutation of the six matching labels exactly when their multisets of six port masks agree. In particular an unused matching label contributes an empty mask, with multiplicity.

The pair and triple intersection cardinalities determine that multiset. Fix i. A port meeting S_i in two labels belongs to both local stars, and one disjoint from S_i belongs to neither. For ports meeting S_i in one label, put j,k in the same class exactly when |S_i∩S_j∩S_k|=1. These (at most two) classes recover the two port masks of the labels in S_i, as an unordered multiset, even if both masks coincide. To recover the global multiset, count each nonempty mask through its smallest port and add empty masks up to six. This proves exact sufficiency at every boundary size, and the same argument works with any fixed number of labels as long as each port is used exactly twice.

## First failure of pair intersections: a real cubic six-pole

Use a 6-cycle with a port at each vertex, grouped into three consecutive pairs E₀,E₁,E₂ along alternating internal edges. Let A be that alternating internal matching, and B the other.

- **Triangle signature.** For each of the three pairs, use its one internal edge and all four remaining ports as one partial matching. Complete the six with one A and two B.
- **Star signature.** Use all six ports as one matching. For each pair, use those two ports and the other two edges of A as one matching. Complete with two B.

Each list hits every port and internal edge exactly twice. Ports in the same pair share two labels; ports in different pairs share one, in both lists. But one port from each pair has triple intersection zero in the first list and one in the second. The triangle profile has row sizes (4,4,4,0,0,0) and the star profile (6,2,2,2,0,0). Thus these particular covers cannot glue under any matching-label permutation, even though all pair intersections agree. The 6-cycle can glue to an identical copy using other choices, so this is not a counterexample to the conjecture.

## Exact small boundary check

For a k-pole, all six mask sizes are congruent to k modulo 2: in a matching, internal edges meet two vertices and ports meet one; cubic degree sum says the vertex count is congruent to k. Add ports one at a time, choosing an unordered pair of labels each time and sorting the six growing masks to quotient by label permutations. After imposing the parity condition, at k=0,…,6 there are 1,0,1,1,10,56,701 signatures, of which 1,0,1,1,10,56,641 respectively have distinct pair profiles. Thus six is the first failure in the abstract parity model, and the two actual covers above realize it at that first size. This finite census applies whether or not every abstract profile has a realizing fragment.

A next concrete test is to compute compatibility sets of triple signatures, rather than just one chosen signature, for six-poles cut from small cyclically five-edge-connected cubic graphs. That would test whether the collision can be repaired by a new partial cover on one side. The present result says exactly what has to match; it makes no claim of universal repair.

## Replay

```js
const wt=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
let S=new Map([["0,0,0,0,0,0",[0,0,0,0,0,0]]]);
const rows=[];
for(let k=0;k<=6;k++){
 const eligible=[...S.values()].filter(v=>v.every(x=>wt(x)%2===k%2));
 const p=new Set(),t=new Set();
 for(const v of eligible){
  let a=[],b=[];
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
   let ij=(1<<i)|(1<<j);a.push(v.filter(x=>(x&ij)===ij).length);
   for(let l=j+1;l<k;l++){let s=ij|(1<<l);b.push(v.filter(x=>(x&s)===s).length);}
  }
  p.add(a.join());t.add(a.join()+";"+b.join());
 }
 rows.push([k,eligible.length,p.size,t.size]);
 const T=new Map();
 if(k<6)for(const v of S.values())for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  const w=v.slice();w[i]|=1<<k;w[j]|=1<<k;w.sort((a,b)=>a-b);T.set(w.join(),w);
 }
 S=T;
}
const E=[0,2,4],O=[1,3,5],P=[3,12,48],covers=[
 [[63^P[0],[0]],[63^P[1],[2]],[63^P[2],[4]],[0,E],[0,O],[0,O]],
 [[63,[]],[P[0],[2,4]],[P[1],[0,4]],[P[2],[0,2]],[0,O],[0,O]]
];
for(const bank of covers){
 const pc=Array(6).fill(0),ec=Array(6).fill(0);
 for(const [B,U] of bank){
  for(let i=0;i<6;i++)if(B>>i&1)pc[i]++;
  let seen=B;
  for(let i of U){const pair=(1<<i)|(1<<((i+1)%6));if(seen&pair)throw Error("not matching");seen|=pair;ec[i]++;}
  if(seen!==63)throw Error("not perfect");
 }
 if([...pc,...ec].some(c=>c!==2))throw Error("not double cover");
}
console.log(rows);
```
