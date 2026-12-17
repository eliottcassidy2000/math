# The Lucas erasure surcharge stays one beyond the first exhausted alias class

In the indexed binary cyclic Lucas observer let N=2^m, A be the submask set of the depth, s=|A|, q=N/s, and H the size of its translate stabilizer. Physical starts are distinct; the only faults are at most f flagged erasures. The [alias-threshold result](https://github.com/eliottcassidy2000/math/blob/fbd4a4132963a1edd7f2364aaa0589709060d531/research/gilbreath-cyclic-lucas-erasures-at-the-window-stabilizer-threshold.md) gives q+f below H, q+H+1 at H, and a q+f+1 lower bound for every f≥H. Here are two extensions:

1. For **every** binary depth mask, the exact cost is **q+f+1** whenever H≤f<2H and f<s.
2. If the support in the quotient by the stabilizer is a cyclic interval (also allowing a relabeling by a unit), the same exact cost holds for **all** H≤f<s. In particular interval quotients have their full pure-erasure frontier. For f≥s no policy works: the adversary can erase every start touching one designated site.

## Fewer than two exhausted blocks

Read the complementary-bit clean tiling, trying the H aliases of each block until one is clean. If a block fails completely, no second block can fail when f<2H. Complete all the other blocks first. Choose a set bit t=2^i outside the high-bit stabilizer run; it exists because H≤f<s. Adding and subtracting t cover the missing block A+b, since toggling that bit keeps a point in its corresponding shifted copy. The two new indexed windows are not from canonical tiling classes (their starts have bit i set, fixed under the stabilizer). They also have different alias classes: the first bit just below the high stabilizer run is missing in the depth, so 2t is not in the stabilizer. Each new window can now be read at H fresh aliases; fewer than H erasures remain, so both return a clean copy. At most q+1 clean reports plus f flagged erasures suffice. The earlier lower bound matches.

This proves the complete frontier for any depth with s=2H, even without an interval hypothesis. For eight sites at depth five, the exact costs for f=0,1,2,3 are 2,3,5,6.

## Interval quotients: the frontier loss charges each exhausted class once

A quotient window has length l=s/H, on a circle of N/H sites, and each quotient start can fail completely only by spending H erasures. Thus at most F=floor(f/H)<l quotient starts are unusable. At every attempted quotient start, use its physical aliases until a clean report or complete failure, remembering a failed start so it need not be read twice.

Find any clean start b by testing quotient starts in order until the first success. Unroll the circle from b, and let y be the first uncovered site after the contiguous covered interval. Try y as the next start; if unusable, try y−1, y−2, … until the first clean window. Always stop when y reaches b+N/H. At most F positions can be skipped on an extension, so its next start is later than the last clean start and its end extends the covered interval.

A skipped start is charged to at most one extension: if that extension chose y−k then the next frontier is y−k+l. Reaching any of the same skipped positions on the next search would require all l−k starts above y up to the new frontier to be unusable, in addition to the previous k unusable starts. That would exhaust l distinct quotient starts (all within one interval of length l), contrary to F<l. Consequently the skipped intervals at consecutive extensions are disjoint and ordered. All are within [b,b+N/H), so no residue is charged again across the wrap. Starts used in finding b may turn up as remembered failures near the other end; they can occur in an extension's loss only once.

Each clean extension adds l−k sites on the unrolled line, and total loss Σk≤F<l. Thus q+1 clean windows cover the circle, and the physical cost is at most q+1+f. Together with the threshold lower bound this is sharp. For N=8, depth three has H=1 and s=4, and the corresponding exact costs are 2,4,5,6 for f=0,1,2,3.

These are resource results for *indexed support* reports. In the [weighted-bank distinction](https://github.com/eliottcassidy2000/math/blob/e21ad1321602cddd33a9103194182115f2f7b942/research/gilbreath-lucas-weighted-nested-banks-and-interval-roundup.md), the fixed optimum also needs the interval's ordering but pays for multiplicity at once; here the loss is charged only after a complete class disappears. Neither mechanism proves a prime-wall statement.

## Exact small decision-tree replay

```js
function solve(N,d){
 const A=Array.from({length:N},(_,x)=>x).filter(x=>(x&d)===x),
   wins=Array.from({length:N},(_,b)=>A.reduce((v,x)=>v|(1<<((x+b)%N)),0)),
   H=wins.filter(x=>x===wins[0]).length, all=(1<<N)-1;
 const memo=new Map();
 function opt(U,F,r){
  if(U===all)return 0;
  if((U|wins.reduce((a,w,b)=>F>>b&1?a:a|w,0))!==all)return Infinity;
  const key=U+','+F+','+r;
  if(memo.has(key))return memo.get(key);
  let out=Infinity;
  for(let b=0;b<N;b++)if(!(F>>b&1)&&((U|wins[b])!==U)){
   const used=F|(1<<b);
   let score=opt(U|wins[b],used,r);
   if(r)score=Math.max(score,opt(U,used,r-1));
   out=Math.min(out,1+score);
  }
  memo.set(key,out);return out;
 }
 return {H,q:N/A.length,v:Array.from({length:A.length+1},(_,f)=>opt(0,0,f))};
}
for(const [N,d,expected] of [[8,5,[2,3,5,6,null]],[8,3,[2,4,5,6,null]],[4,1,[2,4,null]]]){
 const q=solve(N,d);if(JSON.stringify(q.v)!==JSON.stringify(expected))throw Error(JSON.stringify([N,d,q]));console.log(N,d,q);
}
```
