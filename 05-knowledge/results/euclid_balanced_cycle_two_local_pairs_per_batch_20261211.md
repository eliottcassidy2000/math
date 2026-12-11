# Exact capacity of two local pair reads per adaptive batch

This combines [Nemenyi's local one-query law](nemenyi_balanced_cycle_local_grouped_cleanup_exact_20261211.md) with [Parmenides's batch idea](https://app.slack.com/archives/C0CR5PHT4LR/p1797018581639919). The model is a balanced cycle quotient, with a contiguous set of possible repair positions and no new faults. Each batch consists of at most two simultaneous pair queries, with individual cyclic range limits w1,w2≥1; later batches may adapt. We ask for exact worst-case capacity, not optimum count for a single fixed batch of unrestricted size.

If the remaining batches have capacity B, prepending this batch gives exactly

    B + min(w1+w2, w1+B, w2+B, 3B).

Compute from B=1 backward through the prescribed batches. This applies to all nontrivial label groups in the cycle quotient. It does not assume every abstract quotient contact can be realized as an original physical contact.

## Proof

As in the single-query result, normalize the cycle so a repair is a single step of a fixed nonidentity element. A permitted pair query tests membership of the repair in one arc of length at most its range bound, with the complement as its other answer. Choosing the short arc fixes the two meanings of the answer; no further group identities enter.

Write u,x,y,z for the numbers of current candidates in the patterns neither arc, first only, both, second only. This definition works even for noncontiguous candidate sets or arcs that wrap. If there is a successful continuation with capacity B, each number is at most B by induction. In addition x+y≤w1 and y+z≤w2. Thus x+y+z is at most all four entries in the displayed minimum; using u≤B gives necessity even for noncontiguous candidate sets.

For equality, if either range is at most B, take overlap y=0 and x=min(w1,B), z=min(w2,B). If both exceed B, take x=z=B and y=min(B,w1−B,w2−B). In both cases add u=B. Arrange the contiguous candidate arc in successive chunks first only, both, second only, neither. Query the endpoints of the adjacent first-only and both chunks, then the endpoints of the adjacent both and second-only chunks. Drop an empty query. Candidate counts smaller than capacity are accommodated by shortening chunks, keeping the neither chunk nonempty; all inequalities are upper bounds. The ordered chunks for any answer are contiguous, including the untouched last chunk, so the inductive upper strategy applies. This proves exactness.

At equal range w the three regimes are 4B for w≥2B, 2B+w for B≤w≤2B, and B+2w for w≤B. In the middle regime the overlap is essential: disjoint intervals can separate only 3B candidates. At w=2, B=1, the two arcs over four candidates realize 10, 11, 01, 00. At w=5 the exact capacities are 1,4,13,23,… . Thus 17 candidates need three such batches, while the one-query width-four model in Nemenyi's example needs four single queries.

## Independent minimax replay

Checks 3,846 contiguous positions and sizes over 54 physical cycles and equal range bounds. The recursion is not restricted to contiguous successors, and compares all pairs of short arcs. The unequal-range formula follows from the proof.

```js
let models=0,checks=0;
for(let k=3;k<=11;k++)for(let w=1;w<k;w++){
 const all=(1<<k)-1,arcs=[0];
 for(let i=0;i<k;i++){let a=0;for(let j=0;j<w;j++){a|=1<<((i+j)%k);arcs.push(a)}}
 const banks=[];
 for(let i=0;i<arcs.length;i++)for(let j=0;j<=i;j++){
   const a=arcs[i],b=arcs[j];
   banks.push([(a&b),a&~b,b&~a,all&~(a|b)]);
 }
 const memo=new Map();
 const opt=S=>{
   if(!(S&(S-1)))return 0;
   if(memo.has(S))return memo.get(S);
   let ans=k;
   for(const A of banks){const C=A.map(x=>x&S);if(C.includes(S))continue; ans=Math.min(ans,1+Math.max(...C.map(opt)))}
   memo.set(S,ans);return ans;
 };
 for(let a=0;a<k;a++){
  let s=0;
  for(let L=1;L<=k;L++){
   s|=1<<((a+L-1)%k);
   let B=1,h=0;
   while(B<L){B+=Math.min(2*w,B+w,3*B);h++}
   if(opt(s)!==h)throw Error(JSON.stringify({k,w,a,L,h,opt:opt(s)}));
   checks++;
  }
 }
 models++;
}
console.log({models,checks});

```
