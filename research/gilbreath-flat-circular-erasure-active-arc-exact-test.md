# Flat active arcs: exact equality test without scanning opening sizes

Use the [exact floor envelope and active-arc onset](https://github.com/eliottcassidy2000/math/blob/65d4439a1ede54227f83dbd34f38d117c427c515/research/gilbreath-two-batch-active-arc-rounding-onset.md). At the flat orders r=h(2h−1), h≥3, its continuous coefficient is the integer h. The following modular interval test computes exactly whether the integer optimum is hD, and gives a uniform explicit onset.

Write L=2h−1. The arc with L internal boundaries has term
```
t+h(D−floor(t/h)) = hD+(t mod h).
```
Therefore equality requires t=h z. Write z=L q+a with 0≤a<L. For a fixed a define a candidate interval of integers q≥0 by the inequalities
```
r q+h a ≤ hD;
rD−(r−1)(r q+h a) ≤ hD;
mD + [r−m(2m−1)] q + h a
      − m floor((2m−1)a/L) ≤ hD
   (1≤m and 2m−1<r).
```
Each inequality is a half-line, a constant test, or vacuous. Thus at most L integer intervals need testing. If one is nonempty the cost is hD; if none is nonempty the cost strictly exceeds hD. This is necessary and sufficient: substitute t=h(Lq+a) in the exact envelope. Even internal boundary counts are dominated by the preceding odd one, with the same matching cost.

## Explicit onset using whole sets of cuts

The continuous minimizing interval contains
```
rD/(4h+1) ≤ t ≤ rD/(4h−3).
```
To check this, the two endpoints are the crossings of the flat line with the adjacent odd arc lines. At each crossing all other arc lines are lower by strict quadratic concavity in their index. The all-erased line is absent at both endpoints since r=h(2h−1)≥4h+1 for h≥3, and the spent-cost line is no larger than hD. Convexity makes the whole interval optimal. Its length is at least r once
```
D ≥ ceil((4h+1)(4h−3)/4).
```
It then contains a multiple of r. At that opening size all floors in the envelope are exact, so the actual optimum is hD for every such D. For example at h=3 (30 alternating runs) the uniform sufficient onset is D=30. The modular test can give a smaller exact onset, without estimating inactive slopes or choosing a fake unique minimizer. This is a pure report-erasure theorem, not a prime-wall bound.

## First exact onsets

The first four flat h values 3,4,5,6 have last exceptional D equal to 6,22,29,57. The analytic uniform bound above makes these finite certificates; no search at larger D is necessary. For example at h=4, equality holds for D=13 through 20, breaks at 21 and 22, and then holds permanently from 23. So first exactness and permanent onset are genuinely different.

```js
const last=[];
for(let h=3;h<=6;h++){
 const r=h*(2*h-1), U=Math.ceil((4*h+1)*(4*h-3)/4);let bad=0;
 for(let D=1;D<=U;D++){
  let ok=false;
  for(let t=0;t<=h*D;t+=h){
   if(r*D-(r-1)*t>h*D)continue;
   let z=true;
   for(let m=1;2*m-1<r;m++)if(t+m*(D-Math.floor((2*m-1)*t/r))>h*D){z=false;break;}
   if(z){ok=true;break;}
  }
  if(!ok)bad=D;
 }
 last.push(bad);
}
if(last.join()!=="6,22,29,57")throw Error(last);
```
