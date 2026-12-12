# The dyadic shift-graph dual has a sharp logarithmic loss, removable by reweighting

2026-12-12. The [fractional slot palette for Erdős #592](erdos592_fractional_slot_transversal_and_shift_certificate_erdos_20261212.md) uses the shift graph as a control: its ordinary chromatic number is infinite but its fractional number is exactly four. This note computes the asymptotic loss of that specific dyadic certificate and gives a sharper dyadic weighting. It is complementary to the [harmonic Toeplitz certificate](../../research/erdos592-shift-harmonic-dual-and-alternating-mode.md), not a stronger constant and not an application to the complete Darby graph.

On 2^d ordered indices, draw a depth, then a uniform node of the binary interval tree at that depth, then a uniform pair from its left half to its right half. The weight of an independent set is bounded by a directed cut, and every full directed cut is independent: no label is used as both a first and a second endpoint. Thus the largest independent weight is exactly the largest cut weight. Index the depths by r=1,…,d, the number of binary levels *remaining* at a node.

- With the original uniform depth law, the maximum is **1/4 + (log d)/(4d) + O(1/d)**.
- With weights α_r=(2r−1)/d² (heavier on the coarse levels), the maximum is **1/4 + 1/d + O(log d/d²)**.

In terms of the number of labels, changing only the distribution of the depth removes the extra log log n factor; the harmonic certificate still has the better leading constant.

## Exact accounting for drift and lost variance

Write p for the fraction of ones at a node and Δ=(p_left−p_right)/2. The node cut value is p(1−p)+Δ+Δ². Under descent to a uniform child, p is a martingale; the mean square of p−1/2 increases by EΔ². Hence, if p_0 is the total density of ones and W_r=Σ_(s<r) α_s−α_r, the weighted cut score is exactly
```
1/4 − (p_0−1/2)^2 + Σ_r E[α_r Δ − W_r Δ²].
```
Crucially, a bias at a coarse split is charged for every subsequent finer level, not just once. This is why the earlier Cauchy–Schwarz upper estimate O(d^−1/2) was not sharp.

For α_r=1/d and r≥3, the maximum of the local quadratic over Δ is 1/(4d(r−2)), attained at Δ*=1/(2(r−2)). The last two levels contribute O(1/d), giving the upper bound. For α_r=(2r−1)/d² we have W_r=(r²−4r+2)/d²; for r≥4 the maximum is
`(2r−1)^2/[4d²(r²−4r+2)] = d^(−2)(1+O(1/r))`.
The finitely many bottom levels are O(d^−2). Summing gives the second upper bound.

## A single actual cut attains the leading term

Set the root density to exactly 1/2. At a node of 2^r leaves, choose the nonnegative feasible Δ nearest its unconstrained quadratic maximizer Δ*=α_r/(2W_r) whenever r is larger than an absolute constant (r≥5 and r≥10 respectively suffice). The feasible nonnegative values have spacing 2^(1−r), up to min(p,1−p), with a parity-dependent starting point. Choose a near-balanced feasible split at the bottom constant number of levels. This recursion assigns integer numbers of ones to every child and hence produces one cut, not a separate extremizer at each scale.

At every coarse level Δ≤Δ*+2^−r=O(1/r), even when clipped. The variance of p at a node at scale r is at most Σ_(s>r) O(s^−2)=O(1/r). Therefore the probability that a uniform node has p outside [1/4,3/4] is O(1/r). At every other node the desired Δ lies within the feasible range, apart from rounding of size at most 2^−r. The quadratic loss from rounding is W_r·4^−r. On a clipped node the chosen quadratic remains nonnegative for sufficiently large r, so its loss is at most the unconstrained maximum.

For uniform levels the clipped loss is O(1/(dr²)) per scale and the rounding loss sums to O(1/d). For coarse-weighted levels these losses are O(1/(d²r)) and O(1/d²) respectively. The finitely many bottom levels fit the same final error bounds. This establishes both asymptotics.

This sharpens the finite weighted witness on an ordered shift link. It does not give a bounded fractional palette after gluing arbitrary ordinal slots, nor does it decide [Erdős #592](https://www.erdosproblems.com/592). The concrete transfer is that a local bias has a future cost; optimizing each split without counting its downstream variance loses a factor.

## Finite replay

Use integer leaf counts in the two halves. The recurrence below reproduces the first four integer all-cut optima (4,20,100,484), computes more exact finite optima by count DP and independently evaluates the coherent greedy cut above.

```js
function weight(r,tri){return tri?2*r-1:1;}
function exact(d,tri){
 let V=[0,0];
 for(let r=1;r<=d;r++){
  const h=2**(r-1),W=Array(2*h+1).fill(0);
  for(let x=0;x<=2*h;x++)for(let a=Math.max(0,x-h);a<=Math.min(x,h);a++){
   const b=x-a;
   W[x]=Math.max(W[x],weight(r,tri)*4*a*(h-b)+2*(V[a]+V[b]));
  }
  V=W;
 }
 return Math.max(...V);
}
function greedy(r,x,tri){
 if(!r)return 0;
 const h=2**(r-1),q=2*h;
 const delta=tri?(r>=10?(2*r-1)/(2*(r*r-4*r+2)):0):(r>=5?1/(2*(r-2)):0);
 const a=Math.min(x,h,Math.max(Math.ceil(x/2),Math.round((x+q*delta)/2))),b=x-a;
 return weight(r,tri)*4*a*(h-b)+2*(greedy(r-1,a,tri)+greedy(r-1,b,tri));
}
const first=Array.from({length:4},(_,i)=>exact(i+1,false));
if(first.join()!=="4,20,100,484")throw Error(first);
for(const tri of [false,true])for(const d of [4,6,8,10,12,16,20]){
 const den=(tri?d*d:d)*4**d,g=greedy(d,2**(d-1),tri)/den;
 console.log([tri,d,d<=12?exact(d,tri)/den:null,g]);
}
```
