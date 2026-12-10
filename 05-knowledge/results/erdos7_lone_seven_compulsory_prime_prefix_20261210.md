# Erdős #7: compulsory prime prefix in the lone-seven branch

Let Q be the lcm of a hypothetical distinct odd covering system with moduli greater than one. Suppose v₃(Q)≤2, v₅(Q)≤1, and at most one prime between 7 and 131 has its square dividing Q. [The 131-bank reduction](https://github.com/eliottcassidy2000/math/commit/4da1455cd8e1ff1f9dd90153505d79c4a0115c2f) forces that prime to be 7.

**Then every prime from 11 through 29 divides Q. If 343 does not divide Q, both 31 and 37 divide Q as well.** Equivalently, in this branch a missing 31 or 37 forces a third level on the 7-tower. Primes above 131 are unrestricted. This does not exclude the lone-seven branch itself.

Re-use [the capped distortion certificate](https://github.com/eliottcassidy2000/math/commit/ba1a7d12f6f40c59d66c5ec8f2dc6a65a26ecd2c). Cap every prime from 11 through 131 at one, leave 7 unrestricted or cap it at two, and omit one test prime. An omission removes its loss stage and removes its divisor-count factor from future stages. The infinite prime tail is included as in the cited certificate. The exact comparison values are below; a covering requires scaled loss at least 10²⁴.

| Cap on 7 (0 = none) | Omitted prime | Upper bound scaled by 10²⁴ |
|---:|---:|---:|
| 2 | 11 | 712061505842946184278229 |
| 2 | 13 | 774258344504218921053893 |
| 2 | 17 | 855839094635837333200546 |
| 2 | 19 | 884197318791847481896607 |
| 2 | 23 | 927220224238673459109508 |
| 2 | 29 | 967091809991374112795036 |
| 2 | 31 | 976654088308588706016153 |
| 2 | 37 | 999937997219012143520373 |
| 0 | 11 | 739151489188896281287914 |
| 0 | 13 | 802226358472440955872816 |
| 0 | 17 | 884982230933998683566208 |
| 0 | 19 | 913758425843326001134680 |
| 0 | 23 | 957462140466293608842158 |
| 0 | 29 | 997949736369041951321284 |

## Why one midpoint check cannot certify a prefix

If all omitted primes are in the same schedule and depth-cap block, the exact comparison functional is monotone in the omitted prime: after deleting the larger candidate, the retained ordered prime sequence is coordinatewise no larger. The levels and distortion parameters at corresponding positions are identical. A smaller prime both gives stochastically larger comparison exponents passed to later stages and increases its own reciprocal prime-power sum. The hinge is nondecreasing in its allowed load. Thus the largest omitted prime controls its block's earlier omissions. This argument concerns the analytic comparison functional, not necessarily the rounding error of the finite replay. The table checks each prime directly and does not apply monotonicity across a schedule boundary.

## Exact replay

Keep the setup, run function, and schedule from the cited certificate. Replace its original cases and final loop with:

```js
const cases=[[2,11,"712061505842946184278229"],[2,13,"774258344504218921053893"],[2,17,"855839094635837333200546"],[2,19,"884197318791847481896607"],[2,23,"927220224238673459109508"],[2,29,"967091809991374112795036"],[2,31,"976654088308588706016153"],[2,37,"999937997219012143520373"],[0,11,"739151489188896281287914"],[0,13,"802226358472440955872816"],[0,17,"884982230933998683566208"],[0,19,"913758425843326001134680"],[0,23,"957462140466293608842158"],[0,29,"997949736369041951321284"]];
for(const [depth,p,upper] of cases){
  const caps={};
  for(const q of primes)if(q>=11&&q<=131)caps[q]=1;
  if(depth)caps[7]=depth;
  const actual=run(p,caps,schedule)[3];
  if(actual!==upper||BigInt(actual)>=W)throw Error(JSON.stringify([depth,p,actual,upper]));
}
```
