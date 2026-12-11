# One cyclic gap gives the shortest controlled reset and the exact random full-bank clock

**Proved.** Use the [monotone slice chart](ramanujan_monotone_frontier_minimum_staircases_coset_trees_20261211.md), with all output translations available as single letters. Project to the least common cyclic step period D, so that physical minimum rank is attained exactly when the quotient alphabet collapses. Use positive step words even for orientation-reversing slices. For D=1 there is nothing to erase; take the shortest length to be zero. For D≥2 define
```text
W(a) = largest cyclic a-window sum over all slices and offsets.
a_0 = 1,   a_(t+1) = W(a_t).
```
The **exact shortest** length to minimum rank is the first t with a_t=D. In particular it is at most D−1, and equality holds if and only if, within **each** slice separately, the nonunit steps are only zeros and twos and alternate cyclically. A slice of all ones is allowed. This is a larger equality class than for the stochastic clock. For example, the period-five step word (0,2,0,2,1) takes four controlled letters, the same as a single adjacent edit, but its random clock is strictly faster at the first possible reset deadline.

There is also an exact distributional identity. Draw the slice and its translation independently uniformly at every letter. Let B be the absorbed chain on 0,...,D that from a reads one uniformly chosen cyclic a-window of one uniformly chosen positive step word. If R is the first time the whole alphabet has minimum image size, then
```text
Pr(R <= t) = D * Pr_1(B_t = D)
           = Pr_1(absorption time <= t | eventual exit at D).
```
More generally, if a nonempty initial quotient subset has cyclic gaps b_1,...,b_j summing to D and is uniformly translated before the random word, its collapse probability at t is exactly `sum_i Pr_(b_i)(B_t=D)`. The singleton has a single gap D. This identity concerns the freely driven single-site transformation bank, not the physical width-m Rule 30 source bank.

## Gap conservation and control

Track one oriented gap for each adjacent pair of original quotient sites, even if its current length is zero. Positive lifts of the whole composition send these to nonnegative lengths summing to D; for a negative composition reverse the output orientation in measuring lengths. A homogeneously oriented next slice takes a gap of length a to the sum of its a intervening steps in the positively oriented slice, with a starting offset determined by the current physical endpoint. For a negative previous composition, use the other endpoint as the start in the ordinary positive slice order. This sign bookkeeping does not change the allowed window sums. Collapse occurs exactly when one (necessarily unique for a fixed word) gap has length D and all others are zero.

Nonnegative steps make W nondecreasing. Every gap at time t is at most W iterated t times from 1. To attain that bound, mark an original unit gap at a maximizing offset for the first slice; at every step choose the current letter's output translation to put the relevant endpoint at the maximizing offset for the next slice. The orientation of the next input ordering is already known, so choosing the correct endpoint is no restriction. Translation is part of the letter, costing no extra step. This constructs one actual word, not a path formed from separately attainable maxima. Using doubled step words and sliding windows gives the table in O(S D²) integer operations for S slices; a maximizing offset at each visited row constructs the word.

For 0<a<D, at least one slice has nonconstant a-windows (otherwise every slice's least period divides a), so W(a)≥a+1 by the integer mean. To take exactly D−1 steps, every visited increment must be +1, hence W(a)=a+1 at all interior a. For a step word w, the maximum excess `window sum − window length` equals the span of the integer partial sums of w−1: one may go cyclically from a minimum of the partial-sum path to a maximum, since total excess is zero. Span at most one is exactly the alternating-zero/two condition. The period-five example satisfies it but has two zeros. A gap starting at one must rise by one on each of its first D−1 letters to reach D at that time; its first-step chance to do so in the example is twice that of the canonical edit, and each later advancing row has probability at least that of the canonical edit.

## Why one random gap suffices

Choose a uniformly random initial unit gap. Its initial offset is uniform. After any letter, the orientation and new length do not depend on that letter's additive shift, and the physical start of the gap for the next slice is uniform conditional on its length history by the fresh shift. Thus its lengths have law B from 1. For any fixed word that has collapsed, exactly one of the D original gaps is full, and before collapse none is full. Averaging over the marked gap gives the identity. For a uniform translate of a subset, the offset of each distinguished gap is initially uniform, and the same argument sums over its gaps. The window mean makes B a martingale, and the finite-state chain reaches the endpoints almost surely because each interior state has a positive transition to a strictly larger state, so `Pr_1(eventual exit at D)=1/D`.

In particular the [all-deadline conditional comparison](https://github.com/eliottcassidy2000/math/commit/dc72de8891a610692383693ef4e32a7035de3f8d) becomes an all-deadline comparison for resetting the *entire* alphabet. For D≥4 [Fermat's sharp deadline test](fermat_monotone_frontier_sharp_deadline_rigidity_20261211.md) at distance D−1 transfers to the full-alphabet reset CDF: equality there forces the canonical single adjacent defect. Its sharp mean is `S D (D²−1)/6`. In the canonical absorbed walk both neighboring transition probabilities equal `p=1/(S D)`; the function `u(a)=a(D²−a²)/(6pD)` vanishes at the endpoints and solves `-p Delta u(a)=a/D`. It equals the mean absorption time multiplied by the indicator of upper exit, by the first-step equation and the harmonic upper-exit probability a/D. Divide u(1) by 1/D. The all-deadline comparison gives the same number as an upper bound in the whole class.

## Provenance and replay

The [November literal tournament-route session](https://github.com/eliottcassidy2000/math/commit/ca8b27da2b3e37a6ab4e9cdccb33e7c03ab9ac10) separated actual simultaneous word moves from a route inferred through scalar H values; here the translation witness closes that same logical gap. This is not a tournament or Chan–Pak classification. As a control, [Kisielewicz–Kowalski–Szykuła, §5.2](https://kot.rogacz.com/Publications/Kisielewicz2015ComputingTheShortest.pdf#page=19) explicitly derives the repeated preimage expansion of a cyclic Černý automaton with letters consisting of a single defect and a separate unit rotation. Counting rotations as separate letters produces a different time scale; the bound here cannot be transferred to that generating set.

Replay counts labeled words by exact BigInt subset propagation and compares every tested deadline with the one-gap recurrence. It also verifies the deterministic extremizer criterion for 2,335 examples, including both orientations and the mixed period-three/period-four twelve-symbol case. No Collatz, Rule 30 prize, or discrepancy Helly claim is made.

```js
const md=(x,d)=>(x%d+d)%d;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function* weak(n,k,a=[]){if(n===1){yield [...a,k];return}for(let i=0;i<=k;i++)yield*weak(n-1,k-i,[...a,i])}
function check(ss,sg){
 const d=ss[0].length;
 const ds=s=>s.findIndex((_,i)=>i&&s.every((x,j)=>x===s[(i+j)%d]));
 const per=s=>ds(s)<0?d:ds(s);
 const D=ss.map(per).reduce((x,y)=>x*y/gcd(x,y),1);
 if(D!==d)return false;
 const W=Array.from({length:d+1},(_,a)=>Math.max(...ss.flatMap(s=>s.map((_,i)=>Array.from({length:a},(_,j)=>s[(i+j)%d]).reduce((x,y)=>x+y,0)))));
 let z=1,min=0;while(z<d){z=W[z];min++}
 const slow=ss.every(s=>(()=>{let a=[0];for(let x of s)a.push(a.at(-1)+x-1);return Math.max(...a)-Math.min(...a)<=1})());
 if(slow!==(min===d-1))throw Error("slow class");
 const maps=ss.flatMap((s,j)=>{
  let x=0,a=s.map(y=>{const z=x;x+=y;return z});
  return a.map((_,c)=>a.map(y=>md(c+sg[j]*y,d)));
 });
 let seen=new Map([[(1<<d)-1,1n]]), dist=new Map([[1,1n]]), first=-1;
 for(let t=0;t<=d+1;t++){
   let C=0n;for(const [m,n] of seen)if(!(m&(m-1)))C+=n;
   if(C&&first<0)first=t;
   if(C!==BigInt(d)*(dist.get(d)??0n))throw Error("full law "+[d,t,C,dist.get(d)]);
   const next=new Map(),dn=new Map();
   for(const [m,n] of seen)for(const f of maps){
    let M=0;for(let i=0;i<d;i++)if(m>>i&1)M|=1<<f[i];
    next.set(M,(next.get(M)??0n)+n)
   }
   for(const [a,n] of dist)for(const s of ss)for(let i=0;i<d;i++){
    let b=0;for(let j=0;j<a;j++)b+=s[(i+j)%d];dn.set(b,(dn.get(b)??0n)+n)
   }
   seen=next;dist=dn;
 }
 if(first!==min)throw Error("shortest word "+[first,min]);
 return true;
}
let n=0;
for(let d=2;d<=7;d++)for(const s of weak(d,d))if(check([s],[n%2?1:-1]))n++;
if(!check([[0,2,0,2,1]],[1]))throw Error("multi-edit witness");
if(!check([Array.from({length:12},(_,i)=>[0,2,1][i%3]),Array.from({length:12},(_,i)=>[0,2,1,1][i%4])],[1,-1]))throw Error("3/4 menu");
console.log({banks:n+2});
```
