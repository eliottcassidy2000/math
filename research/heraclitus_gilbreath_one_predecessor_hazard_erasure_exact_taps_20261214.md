# Exact erasure budgets for the one-predecessor hazard, not just the fixed suffix

The [fixed suffix compacted deletion results](https://github.com/eliottcassidy2000/math/blob/59537cd4d364f434ce745cf0c9bfa70158244650/research/gilbreath_cap14_compacted_deletion_both_sides_blind_20261214.md) and [fixed suffix gap-register repair](https://github.com/eliottcassidy2000/math/blob/09dc8d07394160ba1c5cdd8dd4b9ec8c6c0fc5fb/research/gilbreath_suffix_decision_gap_erasure_and_linear_checksum_20261214.md) recover the decision today. Here the checksum must work **before it knows whether or which older gap will be attached**. The decoder sees the old half-gap y, or sees y=0 as the no-prepend option. The old gap must give an all-prime-admissible extension for the true shape, but need not respect the original cap or homogeneous mode at the new join.

Trust the deepest ordinary Rule 90 block (width ten at 57 labels, seven at 58). At either size the checksum is one retained bit, with a fixed bank of distinct reads; when there is an erasure its raw address is known to the encoder and decoder. The target is the pair (successor flag, earlier hot-trial set) at the extended shape.

| Labels | Conflicts with some admissible old gap or no prepend | Minimum bit taps, clean | Minimum bit taps, one named erasure | Minimum full gap reads, clean | One named whole-gap erasure |
|---:|---:|---:|---:|---:|---|
|57|18|4|7|3|Impossible|
|58|17|4|6|3|Impossible|

At 58 the clean four-bit bank is {3,12,105,165}, and the earlier full-shape six-bit bank {3,4,78,90,165,166} is still optimal with one bit erased. At 57 the clean bank is {0,9,30,165}; the seven-bit bank is {0,1,30,31,37,165,166}. Bit IDs are 3 times the gap address plus the low-to-high bit index. Clean full-gap witnesses at 57 and 58 are respectively {0,10,55} and {1,13,55}.

The clean optimum has a new failure mode after a gap loss. At 58 labels, shapes 4 and 5 in the pinned zero-based shape order have the same trusted block and differ only at gap address 55. Both accept the very same older full gap 8. Their hazard outputs then differ. Erasing that original gap defeats any checksum, even if all other gaps arrive and the checksum has an unrestricted alphabet. That example does not require a virtual, inadmissible prepend. At 57 size, some such singleton-gap conflicts already occur without any prepend.

## Proof and exact replay

For each doubleton fiber, put an edge between the candidates iff there is a common legal y at which their decisions differ. The checksum must assign opposite bits on every such edge, because the decoder can be given the witness y. This is sufficient too: among shapes matching a trusted block, a checksum and the known y, all remaining admissible shapes give the same answer.

The [left-edge transfer identity and live/stopped state](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) make that existential test finite. If S_A,S_B are the two left-edge sums, scan y through 7+max(S_A,S_B); past that point both hazard outputs are individually stationary. A stationary disagreement is a legal conflict: for each odd wheel prime the two admissible original shapes forbid at most two joint predecessor phases, and the CRT gives arbitrarily large jointly legal y. This use of the affine tail is separate from using the sum to classify the transfer values.

For a fixed survivor bank the same one-bit projection criterion applies as in the [six-wire repair](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md): project conflict endpoints to observed words, then test looplessness and bipartiteness. Search a projected graph for each possible single erasure. To exhaust smaller banks, a conflicting pair with fewer than r+1 selected differences forces the addition of the missing number from its difference support, for r=0 or r=1. Once such pair-distance constraints pass, enumerate any remaining tap additions if a projected graph is nonbipartite. This secondary search matters: positive distance is not sufficient for a common checksum.

For replay take the [pinned predecessor script](https://github.com/eliottcassidy2000/math/blob/bc9370e9d8bbbce45c0bf1f1b41886e9712517ab/research/replay_gilbreath_cap14_suffix_transfer_across_predecessor_20261214.js) through the line immediately before `const C={};` and append the following. No proof here addresses two arbitrary prepends, genuine prime occurrence, or the prime-2 wall.

```js

const OUT=[];
for(const [n,k,d,j] of [[57,10,44,1],[58,7,44,3]]){
 const {G,R,pairs}=haz(S,n,k,d,j), Z=G.map(init), L=G.map(g=>{let a=g.slice(0,-1),q=[];while(a.length){q.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return q;});
 const sm=L.map(r=>r.reduce((x,y)=>x+y,0));
 const accepted=G.map((g,i)=>Array.from({length:Math.max(...sm)+8},(_,y)=>y===0||pass(g,y)));
 const rows=(a,y)=>y?read(step(Z[a],L[a].reduce((x,q)=>Math.abs(x-q),y))):read(Z[a]);
 const E=[], Efree=[], witnesses=[];
 for(const [a,b] of pairs){const B=7+Math.max(sm[a],sm[b]);let f=false,jt=false,w=null;
  for(let y=0;y<=B;y++)if(rows(a,y).join()!==rows(b,y).join()){
   f=true;
   if(y===B||accepted[a][y]&&accepted[b][y]){jt=true;w??=y;}
  }
  if(f)Efree.push([a,b]);if(jt){E.push([a,b]);witnesses.push(w);}
 }
 const result={n,E,Efree,witnesses,runs:[]};
 for(const unit of [1,3]){
  const X=unit===1?G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1])):G;
  const l=X[0].length,D=E.map(([a,b])=>X[a].flatMap((x,i)=>x===X[b][i]?[]:[i]));
  const bp=new Map(), check=T=>{const key=T.join();if(bp.has(key))return bp.get(key); const adj=new Map,c=new Map;
  for(const [a,b] of E){const x=T.map(i=>X[a][i]).join(''),y=T.map(i=>X[b][i]).join('');if(x===y){bp.set(key,false);return false;} if(!adj.has(x))adj.set(x,[]);if(!adj.has(y))adj.set(y,[]);adj.get(x).push(y);adj.get(y).push(x);}
  for(const x of adj.keys())if(!c.has(x)){const q=[x];c.set(x,0);for(const y of q)for(const z of adj.get(y))if(c.has(z)){if(c.get(z)===c.get(y)){bp.set(key,false);return false;}}else{c.set(z,1-c.get(y));q.push(z);}}
  bp.set(key,true);return true;};
  for(const er of [0,1]){
  let all=[];
  if(D.some(x=>x.length<=er)){result.runs.push([unit,er,"impossible",D.flatMap((x,i)=>x.length<=er?[[E[i],x,witnesses[i]]]:[])]);continue;}
  for(let m=1;m<=7;m++){let witness=null, seen=new Set;
   const go=T=>{const k=T.join();if(witness||seen.has(k))return;seen.add(k);
    const U=D.map(r=>[er+1-r.filter(p=>T.includes(p)).length,r.filter(p=>!T.includes(p))]).filter(x=>x[0]>0).sort((a,b)=>a[1].length-b[1].length||b[0]-a[0]);
    const push=(...ps)=>go([...T,...ps].sort((a,b)=>a-b));
    if(U.length){const [v,c]=U[0];if(T.length+v>m)return;for(let i=0;i<c.length;i++)if(v===1)push(c[i]);else for(let j=i+1;j<c.length;j++)push(c[i],c[j]);}
    else if(er?T.every(p=>check(T.filter(q=>p!==q))):check(T))witness=T;
    else if(T.length<m)for(let p=0;p<l;p++)if(!T.includes(p))push(p);
   };go([]);all.push([m,seen.size,witness]);if(witness)break;
  }
  result.runs.push([unit,er,all,D.map(x=>x.length)]);
  }
 }
 OUT.push(result);
}
const expected=[[57,18,20,4,7,3],[58,17,19,4,6,3]];
for(let i=0;i<OUT.length;i++){const z=OUT[i],seq=[z.n,z.E.length,z.Efree.length,...z.runs.slice(0,3).map(x=>x[2].at(-1)[2]?.length)];if(seq.join()!==expected[i].join()||z.runs[3][2]!=="impossible")throw Error("sharp transport budget");}
if(!OUT[1].runs[3][3].some(([pair,gaps,y])=>pair.join()==="4,5"&&gaps.join()==="55"&&y===4))throw Error("transport witness");
console.log(OUT);
```
