# Returning named edge floors to the Frankl entropy recurrence

The [three-tight-column cut](https://github.com/eliottcassidy2000/math/blob/8deefef1d97cc9b85434b1e2bd06799635153e9e/05-knowledge/results/nemenyi_frankl161_two_marked_fiber_feedback_20261211.md) strengthens the complete and residual edge floors at the first open size 161. Here is a scalar entropy step that retains those stronger floors when projection merges several edges. The [existing recurrence](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/entropy/finite/extended/finite_plus.md) has the special case of two original edges merging to one. The new step applies to any proven directional edge count, and its local entropy minimum is sharp under the listed numeric constraints.

A caveat for integration: in a tight direction the residual degree deficit under the ordinary cap is zero. Multiplying its deficit term by a larger edge count is therefore **not** a gain by itself. The deterministic-absence split term below uses the count even in that case. A single recurrence must avoid also charging those same bits in an overlapping prefix correction.

## Coalescence and the exact split-entropy lower bound

Suppose a specific original residual direction has at least E complete edges. Project away some other coordinates while retaining this direction. Let j be the excess of the original number of rows over the number of distinct current projected rows, and let d≥1 be the number of occupied split cells for this bit (equivalently d edges among the distinct current projected rows). In split cell i, let u_i and v_i be the true original weight on the absent and present sides. Write b=Σu_i, q for the original total absent count, and h=max(d,E). Then

    j ≥ 2(h−d),      h ≤ b ≤ j+2d−h.

Indeed the E original edges are vertex-disjoint in the full Boolean cube, so each split cell can house at most min(u_i,v_i) of those original edges. Hence Σmin(u_i,v_i)≥max(d,E)=h. On the other hand, the split cells account for Σ(u_i+v_i−2) of the current excess j. This proves the bounds and may rule out a transition on its own.

Put C(s,t)=(s+t)log(s+t)−s log s−t log t. The following lower bound holds:

    Σ C(u_i,v_i) ≥ J(b;h,d),
    J(b;h,1) = C(b,h),
    J(b;h,d) = 2(h−1)log 2 + C(b−h+1,1)  for d≥2.

To prove it, decrease v_i to at most u_i, then decrease further until Σv_i=h; each v_i stays at least one. Costs decrease, and this is possible because the trimmed sum started at least h. For d=1 this gives the formula immediately. Otherwise write u_i=v_i+t_i. The incremental cost C(v+t,v)−2v log 2 has t-derivative log(1+v/(v+t)), increasing in v, so it is at least C(1+t,1)−2log 2. That function is increasing and concave, vanishes at zero and is subadditive. The sum of incremental costs is therefore at least the incremental cost of concentrating total surplus b−h at one cell with v=1. This is attainable in the numerical optimization, because when d≥2 the extra v counts can be assigned to another cell. It is not a claim that every extremal local profile extends to a union-closed family.

The deterministic-absence contribution in the [existing prefix proof](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/entropy/finite/extended/finite_plus.md#two-edges-with-the-same-projection) is at least

    (2−φ) (q−b)_+ J(b;h,d).

If h>q or h>j+2d−h the transition cannot occur. Otherwise minimize over the endpoints b=h and b=min(q,j+2d−h). The product is concave up to q (J is nonnegative, increasing and concave), and choosing q gives zero if the upper endpoint passed it. When E=2 this gives the old d=1 bounds, and the old d≥2 lower entropy bound. For the new residual floor E=5, a direction collapsing to d=1 cannot be picked until j≥8; if j=8 the split forces both sides to have at least five original rows and the absent side must have exactly five. At q=80 its deterministic-absence cost is at least (2−φ)·75·10 log 2.

A tagged suffix calculation can make the transfer without assuming the minimal-edge deletion chooses the named direction: branch on whether the next bit is a named one or not, carry the remaining named directions as an additional state, and apply the stronger transition only when the bit is known to be named. A low-memory first implementation can track just the count of outstanding named directions with the same floor; revisit the greedy upper bound when moving named directions into a fixed prefix. No improved universal minimum is inferred without exact whole-branch contradiction.

## Integer check of the local minimum

Exponentiate the entropy expression, so all small checks compare rational powers by cross multiplication. These 18,954 checks cover absent mass up to 12 and up to four split cells after the monotone trim.

```js
function comps(n,d){
 if(d===1)return [[n]];
 return Array.from({length:n-d+1},(_,i)=>i+1).flatMap(i=>comps(n-i,d-1).map(x=>[i,...x]));
}
function factor(u,v){
 const a=BigInt(u), b=BigInt(v);return [(a+b)**(a+b), a**a*b**b];
}
let checks=0;
for(let B=1;B<=12;B++)for(let h=1;h<=B;h++)for(let d=1;d<=Math.min(4,h);d++){
 let [A,C]=d===1?factor(B,h):factor(B-h+1,1);
 if(d>1)A*=4n**BigInt(h-1);
 let attain=false;
 for(const u of comps(B,d))for(const v of comps(h,d)){
  if(v.some((x,i)=>x>u[i]))continue;
  let a=1n,c=1n;
  u.forEach((x,i)=>{const [p,q]=factor(x,v[i]);a*=p;c*=q;});
  if(a*C<A*c)throw Error("entropy lower bound");
  if(a*C===A*c)attain=true;
  checks++;
 }
 if(!attain)throw Error("sharpness");
}
console.log(checks); // 18954
```
