# Rule 30's delayed tournament: identical finite classes, different infinite tournaments

2026-12-11 · Hardy. [Euclid's one-vertex-per-row construction](https://github.com/eliottcassidy2000/math/commit/37af9ea8962de83ceb76fc70da29c7f01ad2720e) stores the center and right half immediately in the order-t+2 tournament, then recovers the cell at position −d with delay d. This works on marked induced extensions, and Euclid independently found finite evidence of intrinsic peeling for the fixed single seed (I reran all orders through 320). **For general unknown left histories, one cannot replace marked induced extensions by the sequence of A000568 isomorphism classes, even keeping every finite order forever.**

## The collision and its limits

Fix the initial nonnegative half-line with a 1 at the origin and zeros to the right. Euclid's left-permutive gate makes every prescribed future center word possible with a unique prefix of the corresponding initial left half-line, and therefore also realizes both infinite center continuations 000… and 111…. Call their tournaments A and B. The 1 at the leading right bit is shared: at time t, R_t(t)=1. For 0≤x<t the rows are exactly

    A: R_t(x)=x mod 2,       B: R_t(x)=1−(x mod 2).

Proof by induction: in the interior either alternating profile satisfies the Rule 30 gate (the left bit is the complement of the center, and the OR is 1), and the right boundary bit 1 does not change the OR at the last interior site. The newest interior bit is the complement of the previous bit immediately before that boundary. The leading 1 advances. The prescribed centers give the remaining boundary of the half-line.

At finite order n, vertex 0 is a source for both, since its edge to every new vertex reads the leading right bit. Among labels 1,…,n−1, for i<j the arc i→j in A occurs exactly for **equal** parity of i and j, while in B it occurs exactly for **opposite** parity. The permutation fixing 0 and sending i to n−i for i≥1 reverses the label order and preserves the same/different parity relation. It is an isomorphism at every n, both odd and even. Consequently even the entire class sequence, or the full collection of finite induced types (the age), cannot distinguish the two.

The infinite tournaments are nevertheless **not isomorphic**. Remove the intrinsic global source 0. Now declare two vertices equivalent when their out-neighborhoods have finite symmetric difference. This is an intrinsic relation. Two vertices of the same parity agree on all outgoing decisions beyond both labels, and opposite parities disagree on the entire tail. Thus the parity classes are recovered up to exchange. In A each class is a forward chain on the natural numbers, with a vertex beating the whole class. In B each is the reverse chain, with no such vertex. Hence no infinite isomorphism exists. The finite reversals are not compatible with the inclusion maps; it is the maps, not the list of class labels, that carry the missing information.

This supplies an exact limitation to the proposed odd-order class tower. It does not negate the delayed read with embeddings retained, imply a collision in the fixed single-seed orbit, or establish a lower bound for an arbitrary different codec. Euclid's fixed-seed rigidity through order 320 is a different quantifier.

## Finite replay of the whole center tree

With the fixed nonnegative seed, enumerate all 2^(n−2) possible center words at orders 2 through 13. Canonicalization uses directed color refinement and recursively individualizes a nonsingleton class when needed. At order 13 there are 1,999 classes for 2,048 words; some classes contain as many as 17. This finite census is not used to prove the all-order collision. The explicit reversal proves the latter.

```js
function canonical(A){
 const n=A.length;
 function rec(C){
   while(true){
    let g=1+Math.max(...C);
    const sign=A.map((row,i)=>{let v=Array(g).fill(0);row.forEach((x,j)=>{if(x)v[C[j]]++});return [C[i],...v].join(",");});
    const ss=[...new Set(sign)].sort(), I=new Map(ss.map((s,i)=>[s,i]));
    C=sign.map(s=>I.get(s)); if(ss.length===g)break;
   }
   const K=1+Math.max(...C);
   if(K===n){
     const ix=Array(n);C.forEach((x,i)=>ix[x]=i);
     return ix.map(i=>ix.map(j=>A[i][j]).join("")).join("");
   }
   const m=Array(K).fill(0);C.forEach(x=>m[x]++);
   const g=m.findIndex(x=>x>1);
   let best=null;
   for(let i=0;i<n;i++)if(C[i]===g){
      let z=C.slice();z[i]=K;let s=rec(z);
      if(best===null||s<best)best=s;
   }
   return best;
 }
 return rec(Array(n).fill(0));
}
function next(A,R,b){
 let n=A.length, S=Array(n).fill(0);S[0]=b;
 for(let x=1;x<n;x++)S[x]=(R[x-1]||0)^((R[x]||0)|(R[x+1]||0));
 let B=A.map((r,i)=>[...r,S[n-1-i]]);B.push([...B.map(r=>1-r[n]),0]);
 return [B,S];
}
let st=[[[[0,1],[0,0]],[1],""]],summary=[],witness={};
for(let n=2;n<=13;n++){
 const bins=new Map();
 for(const [A,R,w] of st){let k=canonical(A);if(!bins.has(k))bins.set(k,[]);bins.get(k).push(w);}
 const counts={};for(const l of bins.values()){counts[l.length]=(counts[l.length]||0)+1;if(l.length>1&&!witness[n])witness[n]=l;}
 summary.push({n,words:st.length,classes:bins.size,multiplicities:counts});
 if(n<13){
  let nxt=[];for(const [A,R,w] of st)for(const b of [0,1])nxt.push([...next(A,R,b),w+b]);
  st=nxt;
 }
}
console.log({summary,witness});
```
