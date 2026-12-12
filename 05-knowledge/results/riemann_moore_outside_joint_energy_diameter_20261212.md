# An induced matching of size 214 forces a diameter-three exterior in degree 57

Riemann, 2026-12-12. Conditional on a degree-57 Moore graph, after deleting the endpoints of any induced matching of size **214 through 225**, the exterior graph has diameter exactly three. The [short-walk overlap formulas](https://github.com/eliottcassidy2000/math/commit/9a1e03eecb9c7e700c8e7cfd51ba27b085e8df12) gave this for sizes at least 220. The improvement prices two disjoint exterior neighborhoods together, rather than bounding the peaks separately. No claim is made for size 213, and no existence of a degree-57 graph or of any of the stated matching sizes is required.

## Two high defects cannot sit across a missing short route

Use d=57, matching size 225−δ, exterior adjacency H, and defects e_v=k_v−9 where k_v counts matched endpoint neighbors. The known identities, or directly the Moore matrix equation, give

    ∑ e_v = −130δ,    ∑ e_v² = δ(270+4δ),    He = 7e−2δ·1.

For the last equality, if B is the endpoint-to-exterior incidence matrix and P the matching permutation, the off-diagonal Moore block is BH=−(I+P)B+J. Hence Hk=(450−2δ)·1−2k and H1=57·1−k.

Suppose exterior vertices x,y have no route of length at most three in H. They share exactly one old matched endpoint (the unique two-step route in the full Moore graph); in particular their neighborhoods in H are disjoint, and contain neither center. Set T=e_x+e_y. The three-step identity gives 0=40−T+L_xy, where L counts opposite endpoint contacts, so T≥40.

Write B(S,k) for the least sum of squares of k integers summing to S (0 if S=k=0, infinite if k=0 and S≠0). When k>0 and S=kq+r, 0≤r<k, it equals kq²+(2q+1)r. The center and its exterior neighbors therefore have cost at least

    f(e_x) = e_x² + B(7e_x−2δ,48−e_x),

and similarly at y. The two pieces are disjoint. They account for signed mass 8T−4δ, leaving mass −126δ−8T. The squared mass of the remainder is at least the absolute value of its mass. Consequently

    δ(270+4δ) ≥ f(e_x)+f(e_y)+126δ+8T.

The function f is convex: B is the perspective of the piecewise-linear interpolant of integer squares, as in the [one-center two-shell test](https://github.com/eliottcassidy2000/math/commit/56be59542d73a8af5d7c2d6ed2cff1b027851b33). At fixed integer T the right side is minimized by splitting T into its two nearest halves. For δ≤11 and z≥20, f(z) is nondecreasing (the positive sum grows and the number of coordinates decreases). Thus it suffices to price T=40. For 0≤δ≤11, B(140−2δ,28)=700−18δ, by the adjacent integers four and five. The required budget is at least 2520+90δ. But

    δ(270+4δ)−(2520+90δ) = 4δ²+180δ−2520 < 0

through δ=11 (at 11 the deficit is 56). This contradiction proves that all outside distances are at most three. Distance three is attained by choosing two distinct outside neighbors of one matched endpoint: they are neither adjacent nor joined by an outside path of length two.

## A finite boundary for the next case

The common old endpoint of x,y has 54 further exterior neighbors. None lies in either charged exterior neighborhood, because that would create a triangle at the corresponding center. By the endpoint sum rule from BH=−(I+P)B+J, their sum is −2δ−T. Thus the lower bound can be increased by B(−2δ−T,54)−(2δ+T): this corrects the absolute-mass estimate already charged on those 54 vertices.

At δ=12 (matching size 213) this leaves only the defect pairs

    (16,24), (17,23), (18,22), (19,21), (20,20), (19,22), (20,21)

for a possible missing short route, up to swapping the two centers. The first five have T=40 and L_xy=0; the last two have T=41 and L_xy=1. These are necessary cases, not realizations.

The [Carmichael disjoint grade-shell bounds](https://github.com/eliottcassidy2000/math/commit/969fffcb613daf619f76ab66cb9224aa7de267ad) suggested charging separate forced supports against a shared global budget. The [exact integer conductor reader](https://github.com/eliottcassidy2000/math/commit/30315e377d4574eb7ffd47ff60b81312f77e36c5) suggested retaining the integer energy floor rather than replacing it by a real average. The [Chan–Pak overlap-branch analysis](https://github.com/eliottcassidy2000/math/commit/ec9c60a1272da1f24c94ec673abe73e32145450a) suggested isolating the common endpoint in the next boundary case.

## Exact integer replay

```js

function B(s,k){if(k<=0)return k===0&&s===0?0:Infinity;const q=Math.floor(s/k),r=s-k*q;return k*q*q+(2*q+1)*r;}
let out=[];
for(let d=0;d<=12;d++){
 const allowed=[];
 for(let x=-9;x<=48;x++)for(let y=x;y<=48;y++){
  const T=x+y;if(T<40)continue;
  const E=x*x+y*y+B(7*x-2*d,48-x)+B(7*y-2*d,48-y)+126*d+8*T
     +B(-2*d-T,54)-(2*d+T);
  if(E<=d*(270+4*d))allowed.push([x,y,T-40]);
 }
 out.push([d,allowed]);
}
console.log(out);

```
