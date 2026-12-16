# Same directed pair counts, different adaptive depths

**FINITE-EXACT.** Allow one false alarm (0 to 1), no hidden ones, and one located erasure. Separate the center from three rivals by physical once-only queries. Bank U has rows

    C 00001111
    A 10011001
    B 01011010
    D 00111100

and bank V complements all bits. Both banks have exactly two disagreements in each direction for every pair of distinct rows: all rows have weight four and pair distance four. Both cost seven fixed reads. The adaptive optima are **six for U, five for V**. Equivalently, replacing the false alarm by a hidden one on the same bank U improves feedback, although every isolated pair is unchanged in difficulty.

In one pair, each orientation allows one common one-answer charged to a different row. For projected orientation counts x,y, a common report therefore exists iff max(0,x−1)+max(0,y−1)≤1: erase the excess positions. Since each orientation has exactly two positions in this example, separating any center–rival pair requires all four differing positions. Their union is seven positions.

On the center-zero positions of U, the masks of rival disagreements are 1,2,4,7. On the center-one positions they are 0,3,5,6. Complementing exchanges the sets. Each set has two contacts per rival and one joint contact per rival pair; only one set has a joint contact for all three rivals. Thus the *polarity of a triple contact* is absent even from the complete directed pair-count table.

## Adaptive replay

A state records the unread columns, each consistent world's remaining alarms and the common erasure allowance. A zero to a true one eliminates that world. A one to a true zero spends its alarm. A leaf is legal exactly when the center or all rivals have been excluded. Minimize over the next query and maximize over its reports. This supplies both bounds and never rereads a coordinate.

```js
const U=["00001111","10011001","01011010","00111100"];
const complement=W=>W.map(w=>w.replace(/[01]/g,c=>c==="0"?"1":"0"));
function depth(W) {
 const M=new Map();
 function go(S,A,E){
  if(A[0]<0||A.slice(1).every(a=>a<0))return 0;
  const k=S+"/"+A.join()+"/"+E;
  if(M.has(k))return M.get(k);
  let best=Infinity;
  for(let i=0;i<8;i++)if(S>>i&1){
   const T=S^(1<<i);
   const Y=go(T,A.map((a,j)=>Math.max(-1,a-Number(W[j][i]==="0"))),E);
   const N=go(T,A.map((a,j)=>W[j][i]==="1"?-1:a),E);
   best=Math.min(best,1+Math.max(Y,N,E?go(T,A,E-1):0));
  }
  M.set(k,best);return best;
 }
 return go(255,[1,1,1,1],1);
}
if(depth(U)!==6||depth(complement(U))!==5)throw Error("directional depth");
```

Compare the [equal-Hamming counterexample](https://github.com/eliottcassidy2000/math/blob/efb452898550ec82a1a382c1e3c646a66f63bd3b/research/gilbreath-partial-sharing-equal-hamming-metric-different-read-cost.md), the [all-zero-center directional sunflower](https://github.com/eliottcassidy2000/math/blob/9b13000f3f3e244cea6468b65533acb73bfaab04/research/sunflower-directional-false-flags-and-located-erasures-exact-cost.md) and the [two-word oriented criterion](https://github.com/eliottcassidy2000/math/blob/7cc07e27be3ec1eb72abe24e55b8d7e76f48e78c/research/gilbreath-shift-fifteen-genuine-recourse-directional-erasure-frontier.md). The example is a read model, not a new arithmetic completion.
