# Minimum signs before a named Gilbreath tie: a linear-time interval decoder

**Proved for arbitrary nonnegative integer drivers and integer interval of candidate starts.** On a known right-hand diagonal, suppose its first zero tie is named. The minimum number of earlier comparison signs needed to identify the terminal label can be found by a single forward pass. Mark a sign only when the reflected alternative would otherwise merge with the actual path. This solves [the exact hitting-set formulation](https://github.com/eliottcassidy2000/math/blob/0d79b35d0f6c7bef3b0eba25203eb476a0bdd737/research/gilbreath_terminal_tie_minimum_sign_certificate_20261215.md) without enumerating alternative inputs or searching over subsets.

## Interval and merge rule

Let the reference state be x, with next fold u ↦ |u−A| and x≠A until the specified tie. The viable integer values at any time form an interval: restricting to a given strict sign cuts the interval by an integer half-line, and the integer image of an interval by the fold is an interval. For a certificate to succeed, no other starting value may ever reach the reference state. Once two trajectories merge, all future observations agree. Conversely, preventing every such merge suffices: the prescribed final tie requires its own single preimage A. Before a strict fold the only alternative preimage of the next reference state is 2A−x. Thus when 2A−x is in the current interval it must be removed by marking the sign at this fold, or by earlier sign choices.

To track the choices, store left and right integer radii of the viable interval around x. Put d=|x−A|≥1. In coordinates oriented along the reference branch, the radius on the fold's side is r. If not marked, surviving without merging requires r<2d, and the new radius on that side is min(r,d). If marked, the new radius is min(r,d−1) and a merge is impossible. The other radius is unchanged. The two sides reverse orientation exactly when x<A. These rules also apply to an infinite radius. This is an exact two-endpoint state; the only test lost by working modulo an integer would be membership of the *named reflected input*, not reachability of an arbitrary congruent value.

## Greedy optimality

At a step where the unmarked fold is safe, temporarily delete a mark made by a proposed optimal policy. The resulting radius increases by at most one and only on its original side. Follow that policy afterward. If a later fold was marked already, or is unmarked and safe for the larger interval, the difference stays at most one because the matching updates are minima, with swaps on the same reference turns. If no unmarked fold becomes unsafe, the original mark was unnecessary. Otherwise at the *first* new unsafe fold, the two radii are exactly 2d and 2d−1. Move the deleted mark there. Now the modified radius is d−1 and the former policy's radius is d; the modified state is contained in the former state. Following all later original choices is still safe. This exchange replaces the first optional mark by no more than one later mark, never changes a preceding decision, and proves that the latest-possible greedy policy is optimal. Given the fixed trajectory and drivers, t folds cost O(t) arithmetic operations and O(1) working storage, besides the output marks.

The exact count through p=224743 matches the hitting-set replay: 32,980 strict signs, 19,996 named terminal ties and three seed signs, totaling 52,979. The six counts by number of additional strict signs are 1713, 7540, 7221, 3104, 404, 14. For reference, 121,232 is the uncompressed count in the **first-gap-row** convention; the earlier **prime-row** tally 141,228 includes one trivial positive raw gap per post-seed endpoint. They use the same seed and tie endpoints. The prime replay remains quadratic to supply all actual diagonals; the minimum certificate on each supplied diagonal is linear. No uniform prime tie theorem is asserted.

## Weighted marks: same state, different optimization

Costs need not be equal. With starting gap x=5 and drivers (1,2,2), the actual states are 5,4,2,0. Starting gaps are all positive integers. A sign at the first fold is optional for immediate safety; without it the second fold requires a sign. Either sign alone suffices together with the tie. So if the prices at the first two folds are 1 and 10, greedy pays 10 while optimum pays 1.

For general nonnegative prices use a minimum-cost DP on each of the two original radius sides independently. Assign each comparison to the side affected by its fold after tracking the orientation swaps; safety and cost split exactly. On one side, all possible radii belong to the initial radius, and d and d−1 at the encountered distances (plus ∞ if initially unbounded). For price c the original states r<d stay at cost unchanged, all unmarked states d≤r<2d coalesce at d, and all marked states r≥d coalesce at d−1 with c added. A mark at r<d never improves the transition. Compute both range minima on the old state vector, clear entries r≥d, then point-min the two coalesced costs. Sorted coordinate compression and a range-min tree with lazy range clear give O(t log(t+1)) operations and O(t) working storage. This is an exact minimum-cost algorithm for the supplied trajectory, not the search for a terminal tie.

The [old sign/metric sidecar](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/05-knowledge/results/forest_20260926_gilbreath.md) explains why chronological signs should not be collapsed into a comparison multiset. The [weighted Pascal repair](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) similarly reduces two-sided evidence to exact aggregate costs, but in a binary code rather than a numerical fold. On the arithmetic side, [sign-free residue observations](https://github.com/eliottcassidy2000/math/blob/4d3395b63d70791c9ffc10fd0e2638c7bab3b788/research/ramanujan_gilbreath_signfree_terminal_single_progression_20261215.md) preserve one progression interval for a different target (possible apex heights), not source uniqueness.

## Replay

Run the snippet as JavaScript. Gap starts are all positive integers; no tail primality restriction is used. For an independent small check, enumerating all driver lists of lengths 1–5 with entries 0–5 and reference starts 1–25 gives 15,515 trajectories whose first tie is at the last driver; minimum hitting sets and greedy agree on all of them. Each possible initial gap in that check is at most the sum of the drivers, by iterating |u−A|≥u−A.

~~~js
const S=330000,N=20000,bad=new Uint8Array(S+1),p=[];
for(let j=2;j<=S;j++) if(!bad[j]) {p.push(j);if(j*j<=S)for(let i=j*j;i<=S;i+=j)bad[i]=1;}
const A=new Int32Array(N+1), H=new Int32Array(N), D=new Int32Array(N), histogram=new Int32Array(30), placements=[];
let subtotal=0, endpoints=0, sums=0, nonzero=0;
for(let n=0;n<=N;n++){
 let z=p[n], prev=A[0], tie=-1; A[0]=z;
 for(let r=1;r<=n;r++){
   let v=A[r], q=z-prev;
   if(tie===-1&&r>1){H[r-2]=z;D[r-2]=prev;}
   z=Math.abs(q);A[r]=z;prev=v;
   if(z===0&&tie===-1) tie=r-1;
 }
 if(n<5||tie<0)continue;
 let lo=1,hi=Infinity,count=0;
 for(let j=0;j<tie-1;j++){
  let x=H[j],a=D[j],d=Math.abs(x-a),mir=2*a-x;
  if(x<lo||x>hi||d===0) throw Error("bad path");
  if(lo<=mir&&mir<=hi){
    count++;
    if(x>a)lo=Math.max(lo,a+1);else hi=Math.min(hi,a-1);
  }
  let L=lo-a,R=hi-a;
  lo=L<=0&&R>=0?0:Math.min(Math.abs(L),Math.abs(R));hi=Math.max(Math.abs(L),Math.abs(R));
 }
 subtotal+=count; endpoints++; sums+=tie; histogram[count]++;
 if(count>0)nonzero++;
}
console.log(JSON.stringify({last:p[N],subtotal,endpoints,sums,markCount:subtotal+endpoints+3,hist:Array.from(histogram).filter((_,i)=>i<10)}));
~~~
