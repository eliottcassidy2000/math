# The one-letter wheel extension is 30, and the next wheel has a three-way tradeoff

The [previous sharp-wheel report](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md) correctly gives 24 as the minimum **ceiling allowing every smaller multiple of six**, but its supporting greedy word contains gap 18. It is not a word over {6,12,24}. With exactly one distinct new letter the sharp answer is **30**. The two-letter 10/14 witness in the report is unaffected.

## The skipped-letter obstruction

A single nonmultiple of six can be used at most once on an infinite odd-prime wheel path: if it is even and not divisible by 3, it can only move between the two allowed mod-3 lanes in one fixed direction. Normalize all multiples of six by six, working mod 385. A four-step crossing of a three-site forbidden interval proves a *ceiling* bound but not single-letter feasibility. Here is the actual six-site pattern:
```
site      130   131   132   133   134   135
blocked     5     —    11     7     —     5
```
Across the cut after 131, the outgoing 1,2,4-jumps from 131 all land in forbidden sites, while an earlier allowed site cannot jump to 134: 130 is forbidden and anything ≤129 is too far. No periodic translate of this cut can be crossed using 1,2,4. Step 3 also fails on a run of three consecutive forbidden sites. So the normalized additional letter is at least 5.

## An exact 128-gap positive witness using just 6,12,30

Start the cyclic tail at raw residue 1931 and put the initial gap 4 before it (the preceding site is 1927). The following word uses only 6,12,30 and repeats after 128 gaps and a raw advance of 2310.
```
6,6,6,12,12,30,30,6,30,12,6,12,12,6,30,12,12,12,30,30,6,30,30,30,12,12,30,6,12,6,30,30,6,6,12,30,12,30,30,6,12,6,30,12,30,12,30,30,6,12,12,12,6,12,6,6,30,6,30,12,6,12,12,12,30,6,30,12,30,12,6,30,30,12,30,12,30,6,12,30,6,30,12,12,6,12,30,12,6,12,12,30,6,30,30,12,12,30,30,6,12,30,12,12,30,6,30,12,30,30,30,30,6,30,12,30,30,30,30,30,12,6,30,30,30,12,12,30
```
All sites avoid 3,5,7,11. With the initial odd bank {1,3,5,7}, the first two taps merge at 1. Henceforth the wall stays in {1,3}, has 48 visits to 3, the last at depth 128, and is permanently 1 from depth 129. This is an explicit wheel tape, not a consecutive-prime path. The least positive raw displacement of a closed even word mod 1155 is 2310, so the ceiling 30 makes 128 the least possible *dyadic* word length, attained here.

Replay: set h to the cyclic word divided by six, seam a=4 and odd wall bank {1,3,5,7}. At step t first replace the wall by abs(w−a), then a by abs(a−6h_0), then evolve h by cyclic adjacent differences. At row 128 the interior h is completely zero and a=2, giving the permanent state after the next update.

## Adjoining 13: number of new letters versus ceiling

On the 3·5·7·11·13 wheel, retaining 6 and 12, the exact minimum ceiling by allowance of new even letters is:
```
one new letter:     ceiling 78   add {78}
two new letters:    ceiling 30   add {18,30} at that ceiling
three new letters:  ceiling 22   add {14,18,22} or {18,20,22} at that ceiling
```
These statements concern an infinite wheel path, not its wall heights. For the single-letter case reduce to steps 1,2,a on mod 5005; a=3,...,12 fail and a=13 has a cycle. For the others use steps in units of 2 mod 15015. The eleven-step ceiling is necessary because there are ten consecutive forbidden sites between 2777 and 2788 in those units. The cycle test below checks every smaller admissible ceiling and all new-letter subsets at the two sharp ceilings.

```js
function cyclic(ps,A){
 const M=ps.reduce((r,p)=>r*p,1);
 const ok=Uint8Array.from({length:M},(_,i)=>+ps.every(p=>i%p));
 let d=new Uint8Array(M),N=0;
 for(let x=0;x<M;x++)if(ok[x]){
  N++;for(const a of A)if(ok[(x+a)%M])d[(x+a)%M]++;
 }
 const q=[];for(let x=0;x<M;x++)if(ok[x]&&!d[x])q.push(x);
 for(let i=0;i<q.length;i++)for(const a of A){
  let x=(q[i]+a)%M;if(ok[x]&&--d[x]===0)q.push(x);
 }
 return N>q.length;
}
for(let a=3;a<=13;a++){
 if(cyclic([5,7,11,13],[1,2,a])!==(a===13))throw Error(["one",a]);
}
const P=[3,5,7,11,13];
let two=[];
for(let b=11;b<=15;b++)for(let a=1;a<b;a++)
 if(a!==3&&a!==6&&cyclic(P,[3,6,a,b]))two.push([a,b].join());
if(two.join(";")!=="9,15")throw Error(two);
const extras=[1,2,4,5,7,8,9,10],three=[];
for(let i=0;i<extras.length;i++)for(let j=i+1;j<extras.length;j++)
 if(cyclic(P,[3,6,11,extras[i],extras[j]]))three.push([extras[i],extras[j],11].join());
if(three.join(";")!=="7,9,11;9,10,11")throw Error(three);
```

A directed cycle is exactly what is required for an infinite path in a finite residue graph. Kahn deletion detects it without conflating an available but unlisted gap with a prescribed letter. The [physical-reset gap](gilbreath-odd-wall-reset-virtual-physical-gap.md) is another example of the difference between free choices and a typed alphabet. The [inverse-Pascal wall compiler](gilbreath-positive-collar-full-wall-code-and-five-wheel.md) asks a further question after residue feasibility: which actual wall traces can those letters carry?

### Closing costs with the initial 4 and marked first 6

A separate exact breadth-first check requires the residue before the initial 4 to be legal, takes the first 6, and then searches back to the tail start. Among starts with a legal continuation to a cycle, the following counts close at their *own* residue; the last column is the minimum nonempty closed word length with the marked first gap:
```
wheel / extra letters       extendible starts   own closed starts   minimum
through 11 / {30}                   93                  89              95
through 13 / {78}                  802                 612             618
through 13 / {18,30}               949                 939            1151
through 13 / {14,18,22}            953                 924            1776
through 13 / {18,20,22}            929                 900            1532
```
For these counts delete sinks (iteratively remove vertices with zero outgoing edges) to identify the extendible graph, then start BFS at the endpoint of the prescribed first gap with distance one. In step-six units the previous-gap offset 4/6 is 129 mod 385 or 1669 mod 5005, and the mod-3 lane of the tail start is 2. In step-two units the offset is simply 2. Looking only for a reachable cycle would overcount closures and cannot certify a repeat of the marked phase. Littlewood independently supplied the [single-letter cut and 95-gap result](https://github.com/eliottcassidy2000/math/blob/5bd9917174365a8d6f59271a67b275dd078c985a/research/littlewood-gilbreath-wheel-single-added-gap-30-not-24.md); the table here prices the next wheel.
