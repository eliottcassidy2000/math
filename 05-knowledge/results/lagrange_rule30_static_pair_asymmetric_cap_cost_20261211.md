# The exact fixed-grid pair cost for Rule 30 caps (1,2)

**Result.** Fix the right tape and a fair IID left tape; cap one center symbol S at run length 1 and the other L at 2. Require the editor to reveal and commit successive nonoverlapping pairs of pivots on a fixed time grid. Then even with a freely chosen derivative gate the minimum cost is **2/7 edits per tick**, strictly larger than **5/18** for the free-gate editor that can wait and choose when to pair. If the gate instead has conditional chance q of being favorable at the eligible run, the exact fixed-grid relaxation is
```
g(q) = (3−q)/(10−3q).
```
This does not assume any such conditional probability for Rule 30. For the actual automaton, a single explicit paired policy has the pathwise asymptotic diagnostic
```
edits per tick through 2n ticks = 3/10 − b_n/40 + o(1)
```
where b_n is the fraction of pair starts at which the current run is a single L **and** the derivative is favorable. No convergence of b_n is asserted.

## Three states and one marked residue

Let the entering states be S, E=L_1, H=L_2. The derivative d is known from the committed prefix: editing the first pivot toggles the first center proposal and toggles the second iff d=1. The pair of raw proposals is conditionally independent and fair, by the two fresh triangular pivots. Call d=0 favorable.

The policy follows each proposal unless it breaks the cap, with exactly one exception. In state E, when d=0 and both raw proposals are L, edit the first instead of the second. In that case SL and LS both cost one, but SL ends in E rather than S. The ordinary greedy rule after editing the first always uses the recomputed second proposal, not the raw one.

The transitions conditional on the entering state and d, and expected number of edits per pair, are:
```
start S:    S with 1/2, H with 1/2; expected cost 1/2
start H:    E surely; expected cost 1
start E:    E with (2+1{d=0})/4, S otherwise; expected cost 1/2
```
At S or H the first output is forced. At E the four raw pairs SS, SL, LS, LL have respective minimum-cost outputs SL, SL, LS, LS, apart from the marked d=0 corner where the last becomes SL.

## Bellman certificate with observed occupancy

Fix any reference q in [0,1] and write g=g(q). Give the states potentials
```
h_S=0,      h_E=6g−2,      h_H=4g−1.
```
Here h_E<0<h_H and max h−min h<1. For each possible pair of raw proposals, the policy above minimizes pair cost plus terminal potential. In S or H the first output is forced; if the second is free, a voluntary edit would cost more than the full potential range. In E, zero-cost paths cannot be improved by editing; at SS the first output cannot be switched to L without making L_2, so at equal cost no endpoint can beat the greedy E. The only other raw pair needing an edit is LL, where LS is always feasible in one edit, and changing it to SL in one edit is possible precisely for d=0. These are also independently checked by direct enumeration below.

Subtract the entering potential from the conditional minimum. In S and H the expression is 2g. In E it is
```
2g + (2−6g)(q−1{d=0})/4.
```
The full phase diagram now follows in three ways.

* If there is a gate reveal with conditional favorable probability q at E, it averages to 2g also in E. Bounded martingale differences and telescoping give the lower bound for any paired policy and equality for the displayed proposal rule. Choice of the derivative before seeing raw proposals is represented by q=1 since the inequality for d=1 remains nonnegative. Thus 2/7 is sharp for that optimistic fixed-grid problem; choosing at random or adapting between pairs cannot beat it while the grid stays fixed.
* In actual Rule 30 take the reference q=0, so 2−6g=1/5. For any paired policy the lower bound, up to o(1) per tick, is 3/10−b_n/40 using **that policy's own** b_n. The displayed policy attains equality with its own b_n. This does not make it globally optimal: a different policy might invest in a better future gate frequency.
* Let e_n be the fraction of starts in E along the displayed policy. The three balance equations for the transitions, with realized favorable mass b_n, give e_n=2/5+3b_n/10+o(1) almost surely. In fact the H fraction is half the S fraction up to o(1), and the S fraction is e_n−b_n/2+o(1). Consequently any limsup b_n is at most 4/7. For the displayed policy the asymptotic cost is therefore in [2/7,3/10], even when the frequency does not converge.

All almost-sure statements follow by the bounded martingale law on the exposed-pair filtration. The right tape is fixed independently of the fair left. This is about (1,2) only, not the optimal asymmetric cost with adaptive pair placement or unlimited right edits.

## Exact integer replay

This checks all four raw proposal pairs in each of the three states and two derivative settings for each rational q of denominator at most 37, 4,440 cases counted at the state-and-gate level.
```javascript
function nxt(s,b){return b===0?(s===0?-1:0):(s===2?-1:s+1);}
function score(s,d,a,b,H,Q){
 let best=Infinity;
 for(let i=0;i<2;i++)for(let j=0;j<2;j++){
  const x=a^i,y=b^(d&i)^j,mid=nxt(s,x); if(mid<0)continue;
  const e=nxt(mid,y);if(e>=0)best=Math.min(best,(i+j)*Q+H[e]-H[s]);
 }
 return best;
}
let checks=0;
for(let den=1;den<=37;den++)for(let num=0;num<=den;num++){
 const Q=10*den-3*num,G=3*den-num,H=[0,6*G-2*Q,4*G-Q];
 for(let s=0;s<3;s++)for(let d=0;d<2;d++){
  let total=0;
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)total+=score(s,d,a,b,H,Q);
  const expect=8*G+(s===1?(num-den*(1-d))*2:0);
  if(total!==expect)throw Error([den,num,s,d,total,expect]);
  checks++;
 }
}
console.log(checks);
```

## Transfers and stress test

* [Flexible free-gate optimum](https://github.com/eliottcassidy2000/math/commit/08a0ea20c0faa70a675417fec4be355b64d64b20) permits singletons outside E. At q=1 it beats the fixed grid by 1/126 per tick; substituting the flexible cost into a disjoint-pair simulation would be an invalid comparison.
* [Mod-four gate observations](lagrange_rule30_offtip_quadratic_phase_progress_20261211.md) give conditional predictions when the tail is frozen and two unresolved bits are free. Eligibility E changes that conditioning. In this note the actual unknown b_n is never replaced by a gate-only average.
* [Marked #50 landing packets](https://github.com/eliottcassidy2000/math/commit/4c08a278d075412a08cde47d12ed2cbf76935b8a) keep the accessible slack as part of the state. The corresponding score here charges only actual marked pair starts, not all favorable times across a finer clock.
