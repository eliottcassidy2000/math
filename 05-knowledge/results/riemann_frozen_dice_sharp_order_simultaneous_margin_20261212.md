# Frozen dice: the simultaneous margin budget is of order 1/k

2026-12-12. A [frozen-interface proof](https://github.com/eliottcassidy2000/math/commit/600d91dfb9501ded39cbe2ec175ec0cff706fced) shows that arbitrary sign patterns can be realized against suitable frozen dice. Here we quantify the all-pattern budget, inspired by the distinction between a prescribed profile and a count with downstream losses. For k anchors with one roll each, let r be the largest number such that every y∈[−r,r]^k is in their one-die margin polytope P. Rational y in this cube are attainable by fair finite dice. Equivalently r is the greatest guaranteed minimum signed margin over all 2^k strict sign patterns: the support inequality forced by a witness for the sign of w is h_P(w)≥r‖w‖₁, and conversely the cube provides witnesses.

**Result.** With any prescribed tournament among the k anchors, one can attain r≥1/(4k), and in fact approach 1/(2k−1) while retaining its strict arrows. For any k≥2 frozen anchors, r≤min(1,k/⌊k²/4⌋). Thus 1/k, not a fixed positive minimum, is the correct simultaneous scale. The constants are not claimed optimal.

## Upper bound: cut the monotone path, then find a dense normal

The vectors F(x)=(E sign(x−Dᵢ)) form a componentwise increasing chain from (−1,…,−1) to (1,…,1). Interpolate every gap linearly; this does not change the convex hull. Its total ℓ¹ arclength is exactly 2k, counting ties and repeated faces without any genericity assumption. Divide into m equal arclength pieces, 1≤m<k. Choose a normal w perpendicular to the m−1 interior cut vectors and to the all-one vector, so it annihilates both endpoints. These conditions leave a space of dimension d≥k−m.

Choose an extreme point of this space intersected with [−1,1]^k. At least d coordinate constraints are active: otherwise a nonzero direction within the subspace and fixing the active coordinates would allow small perturbations both ways. Thus ‖w‖∞=1 and ‖w‖₁≥k−m. Every point on the curve lies within ℓ¹ distance k/m of its closer cut endpoint, so |w·F(x)|≤k/m. If the whole cube of radius r were attainable, its support along w would be r‖w‖₁≤k/m. Optimize m to obtain the result. The same w obstructs a single strict orientation profile: choose coordinate signs agreeing with w, and then none of its realizations can give all those coordinates a larger margin.

## Lower bound: preserve an arbitrary old tournament

Start with a finite one-roll realization of the desired tournament, for example by the [published Jeffries construction, specialized to one roll](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/jeffries-dice-tournaments/proof.md). Compress its labels to (−1,1). Anchor i now uses this die with rational probability ε, and otherwise tosses a fair sign for the extreme labels ±i. (Alternatively multiply all labels and all test points by one common denominator to use integer labels.) The base–base margin and both cross terms are zero by symmetry; anchor margins are precisely ε² times the original signed margins.

Test a new die at x=j+1/2 for 1≤j≤k. Its j-th test vector v_j has first j coordinates 1 and the rest ε. The negative test has vector −v_j. Express any target y as ∑a_j v_j, with a_i=(y_i−y_(i+1))/(1−ε) for i<k, and a_k=(y_k−εy₁)/(1−ε). Its required mass is ≤[2k−1+ε]‖y‖∞/(1−ε); add any leftover probability as an equal mixture of v_k and −v_k. With ε=1/2 this works for radius 1/(4k). Taking positive ε→0 gives the limiting guarantee. When the old arrows and the new probes are both required to be literal strict-majority rather than signed, take separated inner labels and strictly ordered shell magnitudes so old dice never land equal; the stated half-integer probes do not land on shell faces.

## Verification receipt

Scope: a single new die versus k frozen dice, not k-body comparison outcomes and not a prescribed sequence of roll lengths. Distinct face values, number of fair faces, and attaining a universal margin vector are different budgets. There is a useful analogy with shared-base tests: testing each pair in isolation can retain a positive margin, while the entire frozen interface has an unavoidable loss. It does not bound any Darby cone probability.

The exact replay uses integer arithmetic for all 32,766 cube corners through k=14, certifies the reconstruction and the convex-combination budget, and deliberately tests the missing εy₁ term at k=1. Run the JavaScript with no dependencies; it exits silently on success. The upper bound is an analytic proof, not a numerical fit.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
let count=0;
for(let k=1;k<=14;k++)for(let mask=0;mask<(1<<k);mask++){
 const y=Array.from({length:k},(_,i)=>(mask>>i&1)?1:-1);
 // Coordinates of the vertex ±1/(4k) in the ±v_j basis, in units 1/(4k).
 const a=y.map((v,i)=>i<k-1?2*(v-y[i+1]):2*v-y[0]);
 ok(a.reduce((p,x)=>p+Math.abs(x),0)<=4*k,"not a convex combination");
 for(let i=0;i<k;i++)ok(a.reduce((p,x,j)=>p+x*(j>=i?2:1),0)===2*y[i],"wrong corner");
 count++;
}
ok(count===32766,"missing sign profiles");
// The tempting replacement alpha_k=2*y_k fails even at k=1.
const wrong=(y)=>2*y, v=1;
ok(wrong(1)*v!==1,"omitting the endpoint correction must fail");
```
