# Two raw interval sums read the sliding 248-gap breach, but three are needed for the whole patch

On the actual depth-172 row around ending-rank anchor k=10,655,463, the interval from k+40 to k+65 inclusive is
```
24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0
```
Use the same segmented sieve as the [old staggered guard](https://github.com/eliottcassidy2000/math/blob/fcaa7420f90089623fec3c1eca55f66c5068cb46/04-computation/gilbreath_staggered_guard_20261215.cjs), slicing the prime tape from k+40−172 through k+65 before folding 172 times. The tape above is actual; the completions below are synthetic. Each entry equal to 0 or 4 can toggle independently. All other entries are supplied exact. There are 8,192 completions, with no additional prime-distribution assumption.

## The cut can slide one site left, but not keep a live breach when it slides right

Exhausting the 55 contiguous cones of widths 17 through 26 shows that *all exact heights* use only the flips a,b,c at relative ending ranks 44,48,50. There are just six height tables on the eight possible active flip patterns, namely
```
10,6,2,2,6,2,6,2
12,8,4,0,8,4,8,4
0,0,0,0,0,0,0,0
2,2,2,2,2,2,2,2
8,4,0,0,4,0,4,0
6,2,2,2,2,2,2,2
```
The index is a+2b+4c. The width-19 cones starting at k+42 and k+43 have identical heights, entry by entry, equal to the fifth table. All six other width-19 cones inside the tape have constant height 2, including the right shift starting at k+44. In particular a read for the original breach is valid unchanged after one shift left, and entirely unnecessary after one shift right. This does not settle arbitrary continuations, whose [minimal state](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) retains additional bits when artificial right inputs are allowed.

## The precise boundary-count answer

In either live width-19 cone the breach occurs iff a=b=c=0, as in the [shared child](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md). Two **raw** contiguous sums suffice: read the height at k+44 and the sum on [k+47,k+50]. A breach occurs iff these are respectively 0 and 16. The second sum includes only the two active heights 4−4b,4−4c and the exact heights 2,6. Equivalently, after removing known heights and dividing by four, the two answers are 0 and 2.

One raw interval sum cannot suffice, even to certify the actual breach. If it omits an active mark, flipping that mark is undetectable. If it includes all three, it can exchange the actual 0 at k+44 with the actual 4 at k+48, producing a safe completion with the same sum. A single XOR cannot decide that singleton over the three active bits, as the earlier degree-three bound shows. If the observer instead counts **flips from the actual tape**, a long interval covering the three marks can certify this one actual breach by returning zero; it cannot decide the verdict over all completions because the interval also contains the nuisance bit at k+46.

For the whole 55-cone patch, the exact heights have four observational classes, labeled (0,1,2,3,1,2,1,2) by the active flip word. The joint cap-four report has three classes, merging classes 2,3. **Either complete report takes three raw interval sums in the worst case, even adaptively.** Three singleton sums suffice. For the lower bound the exact replay groups all 8,192 words by each possible first interval answer; for each first interval some branch has no second interval that separates the needed classes. Intervals with identical sets of toggle sites differ only by supplied constants and are one candidate. This finite lower bound concerns the local patch, not the full staggered descent or the prime wall.

Archive comparisons: [integer knight-query budgets](https://github.com/eliottcassidy2000/math/commit/ee706aaf3c1559527a1e859c80cd5ff93df5dfd3) make the observation family part of the bound; [the golden Petersen pentagon](https://github.com/eliottcassidy2000/math/commit/ad8e35b08a856240cef8dd7ae51957796a0c50fb) concerns how marked comparisons survive transport; [the 998001 antipodal tiling clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0) separates a shared carry from the coordinate that reports it.

## Self-contained finite chart and query replay

```js
const base=[24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0];const I=base.flatMap((v,i)=>v===0||v===4?[i]:[]);const N=1<<I.length;const X=Array.from({length:N},(_,m)=>{const x=base.slice();I.forEach((i,j)=>{if(m>>j&1)x[i]=4-x[i]});return x});const W=[];for(let l=0;l<26;l++)for(let r=l+1;r<=26;r++){const idx=I.map((u,i)=>u>=l&&u<r?i:-1).filter(i=>i>=0);if(idx.length&&!W.some(w=>w.idx.join()==idx.join()))W.push({l,r,idx,val:new Uint8Array(X.map((x,m)=>idx.reduce((s,i)=>s+x[I[i]]/4,0)))});}
const apex=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]};
const cls=[0,1,2,3,1,2,1,2], raw=[4,8,10], cases=[];
const triple=m=>(m&1)|((m>>1)&6);
for(let n=17;n<=26;n++)for(let l=0;l+n<=26;l++){
 const table=Array.from({length:8},(_,u)=>{
   const x=base.slice();raw.forEach((i,j)=>{if(u>>j&1)x[i]=4-x[i]});
   return apex(x.slice(l,l+n));
 });
 for(let m=0;m<N;m++)if(apex(X[m].slice(l,l+n))!==table[triple(m)])throw Error("support");
 cases.push([l+40,n,table]);
}
if(cases.length!==55)throw Error("case count");
for(const [l,n,h] of cases)if(n===19){
 const expected=l===42||l===43?[8,4,0,0,4,0,4,0]:Array(8).fill(2);
 if(String(h)!==String(expected))throw Error("slide");
}
const groups=X.map((_,m)=>cls[triple(m)]);
const exact=groups, cap=groups.map(z=>Math.min(2,z)), deep=groups.map(z=>+(z===0));
function distinguishes(q, ms, goal){
 const seen=new Map();
 for(const m of ms){const t=q.val[m];if(seen.has(t)&&seen.get(t)!==goal[m])return false;seen.set(t,goal[m]);}
 return true;
}
function canTwo(goal){
 for(const q of W){
  const branches=new Map();
  for(let m=0;m<N;m++){const v=q.val[m];if(!branches.has(v))branches.set(v,[]);branches.get(v).push(m);}
  if([...branches.values()].every(ms=>W.some(r=>distinguishes(r,ms,goal))))return true;
 }
 return false;
}
if(canTwo(exact)||canTwo(cap)||!canTwo(deep))throw Error("adaptive read depth");
const all=X.map((_,m)=>m);
const q1=W.find(w=>String(w.idx)==="0"),q2=W.find(w=>String(w.idx)==="2,3");
if(!q1||!q2||W.some(q=>distinguishes(q,all,deep)))throw Error("one-read lower bound");
for(let m=0;m<N;m++)if(+(q1.val[m]===0&&q2.val[m]===2)!==deep[m])throw Error("explicit two-read decoding");

```
