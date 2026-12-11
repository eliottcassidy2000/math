# Exact local cleanup depth on balanced cycle quotients

**Proved over any nontrivial group.** In a balanced k-cycle candidate list with the lie already spent, allow each grouped query at most r≥2 slots contained in one cyclic arc of at most w edges. Here w≥1, and the slots are quotient parts rather than arbitrary original sites. The exact worst-case number of adaptive queries is the first h with B_h≥k, where

    B_0=1,       B_(h+1)=B_h+min(w,(r−1)B_h).

This is an exact range-limited counterpart to [Hardy's unrestricted r^h cleanup](https://github.com/eliottcassidy2000/math/commit/7745b5aad49e062ba2656edf795ed267c795e29a). It applies to the cleanup decision problem on the cycle, not to an arbitrary physical graph whose contracted parts may not realize the listed arc queries.

## Why the readouts are cyclic gap tests

A literal representative is an oriented cycle with one marked nonidentity discrepancy g. Each candidate repairs it at one of the k interfaces, and no further lie is allowed. Multiply each coordinate by its known normalization so the report on each ordinary consecutive edge is the identity and only the wrap edge has discrepancy g. Gauge the label at vertex 0 to 1. Repairing a non-wrap edge then gives all 1 up to that edge and all g (or all g⁻¹, depending on orientation) thereafter; repairing the wrap gives the constant labeling. This description uses only powers of a single element even when the ambient group is noncommutative.

A full local-orbit query on selected quotient vertices has one distinct outcome for each cyclic gap between consecutive selected vertices that could contain the repair. Inside one gap all queried labels have the same relative pattern; across gaps some pair that was on the same side of the step becomes split. The gap crossing the wrap gives the constant relative pattern. Thus a query of at most r positions partitions the candidate edges into at most r gap sets. If its positions lie within an arc of w edges, all gaps but the outside gap are contained in that arc. At most w candidate edges lie in those internal gaps combined.

## Lower and upper bounds with the same recurrence

By induction no decision tree with h more queries can resolve more than B_h distinct candidate positions, even if that candidate set is not contiguous. After a first query made with h+1 remaining, each outcome must have at most B_h survivors. The outside gap contributes at most B_h, and all internal outcomes together contribute at most both w and (r−1)B_h. This proves the upper bound on capacity.

Conversely, suppose the present candidate list is an interval of L≤B_(h+1) consecutive edges, counting the full cycle as an interval with any chosen starting point. If L≤B_h just use the h-query strategy. Otherwise take its first J=L−B_h edges. The recurrence says J≤w and J≤(r−1)B_h. Partition that prefix into at most r−1 consecutive nonempty chunks of at most B_h edges, and query its two endpoints and the internal boundaries. This is at most r vertices, all in an arc of length J≤w. Both the chunks and the unqueried suffix are contiguous candidate intervals of size at most B_h. Apply the induction separately to the surviving interval. This proves achievability for the full cycle and every contiguous restriction.

Equivalently let j be the first nonnegative integer with (r−1)r^j>w. Then B_h=r^h up to h=j, and B_h=r^j+(h−j)w thereafter. The geometric growth of the unrestricted model becomes linear once the physical arc can no longer span r−1 substantial subproblems. For example k=17, r=4, w=5 gives capacities 1,4,9,14,19 and needs four queries rather than the three of unrestricted grouping. At w=1 it is a singleton walk requiring k−1 queries, regardless of how many slots the read format allows.

## Replay

Compare unrestricted minimax over all allowed local query supports with the capacity formula on 10,460 contiguous states across 169 models. Recursion visits 63,999 distinct nontrivial candidate states, including noncontiguous ones that a nonoptimal first query can leave. The transcript check need only use cyclic gap masks because the group argument above identifies those masks exactly.

```js
let checked=0,states=0;
function optimum(k,r,w){
 const Q=[];
 for(let z=1;z<1<<k;z++){
  const A=Array.from({length:k},(_,i)=>i).filter(i=>z>>i&1);
  if(A.length<2||A.length>r)continue;
  const masks=A.map((a,i)=>{
   let y=0,b=A[(i+1)%A.length];for(let j=a;j!==b;j=(j+1)%k)y|=1<<j;return y;
  });
  const gaps=A.map((a,i)=>(A[(i+1)%A.length]-a+k)%k);
  if(k-Math.max(...gaps)<=w)Q.push(masks);
 }
 const memo=new Map();
 function f(S){
  if((S&(S-1))===0)return 0;
  if(memo.has(S))return memo.get(S);
  let u=Infinity;
  for(const q of Q){
   const C=q.map(x=>x&S);if(C.includes(S))continue;
   u=Math.min(u,1+Math.max(...C.map(f)));
  }
  memo.set(S,u);return u;
 }
 const opt=f((1<<k)-1);
 for(let a=0;a<k;a++)for(let n=1;n<=k;n++){
  let S=0,B=1,h=0;
  for(let x=0;x<n;x++)S|=1<<((a+x)%k);
  while(B<n){B+=Math.min(w,(r-1)*B);h++;}
  if(f(S)!==h)throw Error([k,r,w,a,n,f(S),h]);
  checked++;
 }
 states+=memo.size;return opt;
}
let banks=0;
for(let k=3;k<=10;k++)for(let r=2;r<=Math.min(k,5);r++)for(let w=1;w<k;w++){
 optimum(k,r,w);banks++;
}
console.log({banks,checked,states});
```
