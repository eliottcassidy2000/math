# Rule 30 phase routes: exact census without storing the phase graph

[Littlewood’s packed 32-phase computation](https://github.com/eliottcassidy2000/math/blob/46687a907c425b0f7d8c707353b14b93b269c4f3/05-knowledge/results/littlewood_rule30_published_period64_affine_barrier_20261211.md), building on [Cappallo’s preprint](https://hexagonmath.org/2612.00525v2), stops at a zero predecessor because the phase recurrence is then no longer single-valued. Reverse the spatial direction and it is always single-valued. This gives a finite route decomposition over *all* formal periodic boundary words, independent of how any single-seed transient actually chooses a fork.

At phase width 16 the exact longest route between zero columns has length **638,072**. It is attained on one starting necklace, with sixteen rotations. The zero-to-zero routes account for **4,293,693,738 of 4,294,967,296** possible adjacent phase-word pairs (99.97035%). The remaining **1,273,558** pairs lie on zero-free spatial cycles. This is not a claim that the single-seed Rule 30 computation visits all those states or remains everywhere within period 16.

## Reverse equation and the exact first-return decomposition

Let A,B,C be consecutive columns, and write R(C)_t=C_(t+1) on the temporal circle of width w. The local equation is A=R(C) XOR (B OR C). Thus the reverse map

    G(B,C) = (R(C) XOR (B OR C), B)

is total on the 2^(2w) phase states. Let Z be the 2^w states with second word zero.

For a state (A,B) with B nonzero, its predecessor is unique: the equation for C has a reset at any phase t with B_t=1, and the solution obtained by going once around the circle is forced. For B=0 the equation is R(C) XOR C=A, so there are exactly two predecessors if A has even parity, and zero if A has odd parity.

Start from each z∈Z and follow G up to, but not including, the first return to Z. This return always exists. Otherwise a finite route would enter a cycle disjoint from Z from outside that cycle, creating two distinct incoming edges at a nonzero-second-word vertex. Interior vertices on different routes cannot agree, since tracing back their unique predecessors gives their starting zero state. Conversely any vertex outside these routes has an infinite backward path avoiding Z, by unique predecessors everywhere off Z. In this finite graph such a path must cycle, and determinism of G puts the vertex itself on that zero-free cycle. Thus the sum of return times is exactly the number of pairs in the zero routes, and subtracting from 2^(2w) is an exact cycle *vertex count*, not an estimate or cycle-count histogram.

This also gives a smaller first-return map on the zero states: one outgoing edge per word, with indegree 2 at each even word and 0 at each odd word. Backtrack any immediate predecessor of an even zero state along the unique off-Z predecessors until meeting Z; a zero-free backward cycle cannot reach the given zero. This accounts for the two incoming return paths. Width-one and the all-zero loop are included.

## Counting one necklace representative per route class

Temporal rotation commutes with G and preserves Z. Its effect on route lengths is therefore exact, including words with smaller period dividing w. Take the numerically smallest word of each rotation orbit, trace only that route, then weight its length by the full orbit size. This replaces a scan of 2^(2w) graph vertices and their visit labels with O(1) traversal memory per representative. The observed width-16 maximum starts at the word 2853 with second word zero and ends at (39030,0). The final incoming predecessor is (0,61348). An independent forward check using the packed reset solver takes that branch, stays nonzero in its second word at all interior steps, and after 638,071 more steps reaches (2853,0).

| Width | Necklace reps | Longest zero-to-zero route | Zero-free cycle vertices |
|---:|---:|---:|---:|
| 1 | 2 | 3 | 0 |
| 2 | 3 | 5 | 2 |
| 4 | 6 | 29 | 14 |
| 8 | 36 | 668 | 5,510 |
| 12 | 352 | 26,083 | 79,568 |
| 13 | 632 | 72,454 | 188,357 |
| 14 | 1,182 | 157,104 | 113,640 |
| 15 | 2,192 | 270,872 | 279,310 |
| 16 | 4,116 | 638,072 | 1,273,558 |

The path census is a complement to the left-edge single-seed computation, not a substitute. It does not decide which complement of a phase word occurs after a concrete transient, extend the affine-embedding thresholds, or describe arbitrary embeddings.

## Exact replay (JavaScript)

```js
function census(w){
 const n=2**w, left=2**(w-1);
 let reps=0,routed=0,max=0,longest=[],checksum=0,sumExact=0, maxExact=0,seed1=0;
 for(let a=0;a<n;a++){
  let z=(a>>>1)|((a&1)*left), q=1;
  while(z>a){z=(z>>>1)|((z&1)*left);q++;}
  if(z<a)continue;
  reps++;
  let b=a,c=0,d=0;
  do{const prev=((c>>>1)|((c&1)*left))^(b|c);c=b;b=prev;d++;}
  while(c!==0);
  if(a===1)seed1=d;
  if(d>max){max=d;longest=[];}
  if(d===max)longest.push([a,q,b]);
  if(q===w){sumExact+=q*d;maxExact=Math.max(maxExact,d);}
  routed+=q*d;checksum=(checksum+Math.imul(q,Math.imul(a+1,d)))>>>0;
 }
 return {w,reps,routed,max,longest,unrouted:n*n-routed,checksum,sumExact,maxExact,seed1};
}
const rows=[1,2,4,6,8,10,12,13,14,15,16].map(census), last=rows.at(-1);
if(last.reps!==4116||last.routed!==4293693738||last.max!==638072||
   last.checksum!==1094183813||JSON.stringify(last.longest)!=="[[2853,16,39030]]")
 throw Error("census mismatch");
console.log(rows);
const w=16, mask=(1<<w)-1,R=(u,k)=>((u<<k)|(u>>>(w-k)))&mask;
let b=2853,c=0,L=0,atExit=0;
do{const a=((c>>>1)|((c&1)<<(w-1)))^(b|c);atExit=c;c=b;b=a;L++;}while(c!==0);
const exit=b,branch=atExit;
if(L!==638072||exit!==39030||!branch)throw Error("reverse example");
function forward(a,b){
 let u=a^b,v=(~b)&mask;
 for(let k=1;k<w;k*=2){u^=v&R(u,k);v&=R(v,k);}
 return R(u,1);
}
let A=0,B=branch;
for(let k=1;k<L;k++){
 if(!B)throw Error("early forward fork at "+k);
 const C=forward(A,B);A=B;B=C;
}
if(A!==2853||B!==0)throw Error("packed inverse mismatch");
console.log({L,exit,branch});
```

Archive draws: [March’s period-doubling dictionary](https://github.com/eliottcassidy2000/math/commit/68d2c085f67b6edc82e342765402b9922f3b2baa) motivates separating widths; the [phase-pair necklace argument](https://github.com/eliottcassidy2000/math/commit/6c475a5220dc5e24bc01cd701322c50633d5858d) motivates using rotational orbit lengths as weights; [June’s triangular norm](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) suggests keeping the two-word state separate from its quotient mark.
