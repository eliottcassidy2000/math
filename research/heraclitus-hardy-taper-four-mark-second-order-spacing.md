# The four-mark taper optimum has a sharp second term

[The leading small-span bound](https://github.com/eliottcassidy2000/abstract-structures/blob/fefd17eb6651ec5bebf703ee899b736d18684151/abstract-concepts/four-mark-taper-optimal-small-span-conditioning.md) optimizes recovery in the endpoint equations after deleting any two of the six probes. The norm is ℓ∞ on the residuals and ℓ∞ on the recovered values. Let Δ(B) be the infimum of that worst inverse norm over orientations and three positive consecutive log gaps of total B. Then
```
Δ(B) = 9/(2B) + 11/2 + O(B).
```
For right comparisons 02,03,12 (mask 14), the gaps achieving this precision are
```
a = B/3 + B²/27,   b = B/3 − B²/9,   c = B/3 + 2B²/27.
```
In particular equal gaps achieve the leading term but cost a full additional unit at the next order: their constant is 13/2 in the best orientation. Reversing all arrows at the displayed ordering is not a free symmetry for this second term (the comparison residuals are normalized at their source ends). Reflecting the ordered line and carrying the arrows with it is a true symmetry and gives the reversed gap prescription.

## Expansion on a triangle with an attached leaf

The normalized equation for arrow i→j is F_i−exp(−|x_i−x_j|)F_j=R_(ij), as in the [window holonomy test](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md). Traverse the surviving triangle from a chosen root in the direction with positive signed length G. Write l_i for the signed length of its i-th edge (positive along the arrow), P_i=Σ_(j<i) l_j, and W=Σ_i (−P_i+max(0,−l_i)). The inverse-row norm at that root is identically
```
Σ_i exp(−P_i+max(0,−l_i)) / (1−exp(−G)).
```
The magnitude of the coefficient for a backwards edge picks up exp(−l_i), which is why the numerator is not symmetric in arrow reversal. If the omitted triangle vertex is attached to the root by one leaf edge, let p be its signed length on the walk from the leaf to the root. The leaf row norm is exp(−p) times the root row norm plus exp(max(0,−p)): the two sets of residual coordinates are disjoint. For gaps comparable to B these expressions expand, respectively, to
```
3/G + 3/2 + W/G + O(B),
3/G + 5/2 + (W−3p)/G + O(B).
```
Every root and every choice of leaf attachment occurs after a pair of erasures. The inverse norm is the largest of these row norms and the norms for the surviving four-cycles.

The leading orientation classification leaves masks 14, 28, 49 and 35 as the only candidates for 9/(2B) (order 01,02,03,12,13,23 from low to high). In each, exactly three triangles have G=2a, 2b, 2c, and the fourth triangle and all the squares are separated at leading order when the gaps are equal. At equal spacings, maximizing the constant terms over relevant roots and attachments yields:
```
  mask       a-triangle   b-triangle   c-triangle   average
   14            6             4          13/2        11/2
   35          13/2            4            6         11/2
   28          13/2            8            6         41/6
   49            6             8          13/2        41/6
```
For example, in mask 14 the three maxima occur with triangle 012 and leaf 3 attached to 0, triangle 123 and leaf 0 attached to 1, and triangle 023 and leaf 1 attached to 3, respectively. Using unit spacings before division by B, their (G,W,p) triples are (2,−2,−3),(2,0,−1),(2,2,−2); substitution into the leaf formula gives (6,4,13/2).

## Matching lower bound and the spacing correction

The leading classification excludes the other orientations by a strict multiple of 1/B. Any near-optimal design in one of the remaining masks must satisfy each gap g_i≥B/3−O(B²), since it must control the triangle of gain 2g_i and its numerator is 3+O(B). The total constraint gives g_i=B/3+λ_i B² for bounded λ_i with Σλ_i=0. The root and leaf constants in the table then change by only O(B), while 3/(2g_i)=9/(2B)−(27/2)λ_i+O(B). Consequently the three active worst residual modes have constant terms d_i−(27/2)λ_i, where d_i is the displayed table row. Their maximum is at least their average, namely the last column. Taking λ_i=(2/27)(d_i−11/2) in mask 14 or its reflection attains exactly that average to O(B). The square modes stay strictly below it at leading order and cannot interfere. This proves the global second term and also forces the displayed spacing coefficients for any family achieving that second term (up to reflection and o(B²) perturbations).

For all sufficiently small B, the exact optimum is the unique (up to reflection) nearby spacing where the three indicated leaf-row norms are equal. Indeed, after subtracting 9/(2B), these three exact row norms are analytic in (B,λ_a,λ_b) across B=0 with λ_c=−λ_a−λ_b. Their limiting gradients in those two variables are (−27/2,0), (0,−27/2), (27/2,27/2). Zero is in the interior of their convex hull and in no proper sub-hull. All other rows stay separated at the limiting optimal λ (for the same gain, each indicated leaf maximum is strict). Thus first-order necessity for a minimum of a maximum requires all three leaf rows to be active. Their two equality equations have invertible limiting Jacobian, so the implicit function theorem gives a locally unique solution. The asymptotic lower bound already forces every optimizer into this neighborhood or its reflection; the reverse-arrow masks have larger constant. This describes the actual finite-span minimizing design for small B, not only a near minimizer.

A direct numerical inverse of all 15 surviving four-edge matrices gives worst amplification minus 9/(2B) of about 5.503307 with the corrected gaps at B=0.001, versus 6.504002 with equal gaps for mask 14. The calculation concerns the differentiated four-channel design, not the Hardy–Littlewood cancellation of the actual weighted prime windows.

## Integer replay of the constant table

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const dist=(i,j)=>[0,1,2].map(k=>+(k>=Math.min(i,j)&&k<Math.max(i,j)));
const len=(m,i,j)=>{const e=E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));const sign=((m>>e&1)?1:-1)*Math.sign(j-i);return dist(i,j).map(x=>sign*x)};
function table(m){
let out=[];for(let omit=0;omit<4;omit++){const tri=[0,1,2,3].filter(x=>x!==omit);let H=[[0,0,0],...tri.map((x,i)=>len(m,x,tri[(i+1)%3]))].reduce((a,b)=>a.map((x,i)=>x+b[i]));if(dot(H,[1,1,1])<0)H=H.map(x=>-x);if(dot(H,[1,1,1])!==2)continue;
let val=[];for(const root of tri){const u=tri.indexOf(root);let l=[0,1,2].map(i=>dot(len(m,tri[(u+i)%3],tri[(u+i+1)%3]),[1,1,1]));if(l.reduce((s,x)=>s+x,0)<0)l=[...l].reverse().map(x=>-x);let P=0,W=0;for(const x of l){W+=-P+Math.max(0,-x);P+=x;}const base=(3+W)/2;const pd=dot(len(m,omit,root),[1,1,1]);val.push([root,base,base+1-3*pd/2]);}
out.push({omit,H,val,b:Math.max(...val.flatMap(x=>x.slice(1)))});}
return out;}

for(const [m,expected] of [[14,[6,4,6.5]],[35,[6.5,4,6]],[28,[6.5,8,6]],[49,[6,8,6.5]]]){
 const T=table(m), result=[0,1,2].map(i=>T.find(row=>row.H[i]===2).b);
 if(String(result)!==String(expected))throw Error("table "+[m,result]);
}
```
