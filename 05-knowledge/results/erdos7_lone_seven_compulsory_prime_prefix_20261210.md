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


## Individually selected early distortion parameters

The same certificate allows any fixed choice between zero and one-half for each distortion parameter. Using the following fixed early choices, with the old schedule everywhere else and the infinite tail unchanged, strengthens the result: in the lone-seven branch **31 is also compulsory with no cap on 7**, and **every prime through 43 is compulsory when v₇(Q)=2**. The two tighter bounds, for omissions of 31 in the uncapped case and 43 in the capped case, are 0.990310205 and 0.999813440 rounded upward. The selected schedule was found numerically but the values below are exactly replayed integers.

```js
const override={7:330,11:280,13:310,17:310,19:310,23:350,29:290,31:330,37:330,43:370,47:330};
const fixed=p=>override[p]??schedule(p);
const optimized=[[2,41,"995324087222185564135286"],[2,43,"999813439022723640322362"],[0,31,"990310204841332495403449"]];
for(const [depth,p,upper] of optimized){
  const caps={};
  for(const q of primes)if(q>=11&&q<=131)caps[q]=1;
  if(depth)caps[7]=depth;
  const actual=run(p,caps,fixed)[3];
  if(actual!==upper||BigInt(actual)>=W)throw Error(JSON.stringify([depth,p,actual,upper]));
}
```
