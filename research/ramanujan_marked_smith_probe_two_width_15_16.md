# Probe 2: the width-15 plateau and the width-16 drop

For integer exponent spectra matching moments 0 through 5 and the exact read at 2, the least reduced collision ranks at width caps 14, 15, 16 are **25, 25, 22**. Width 15 adds no new smallest collision: the only rank-25 spectra differences there are translates and signs of the width-14 optimum. The width-16 optimum is unique up to sign and translation.

Use the [preceding exact width verifier](https://github.com/eliottcassidy2000/math/blob/3d2c6325c3bd8441bb3fb99cfb6c4dfe1797e973/research/heraclitus_marked_smith_rational_probe_third_width_and_sharp_frontier_20261215.md). In its transformed coordinates the exponent difference is (1−x)C(x)R(x), up to replacing x by −x and changing overall sign, with C=(1+x)^6(2+x). Since the incumbent 25 is below C(1)/2=96, evaluation at 1 forces the (1−x) factor. The witness coefficients of R (before padding) are
```
width 14 or 15: (1,−3,5,−6,5,−3,1)
width 16:       (1,−3,6,−8,9,−8,6,−3,1).
```
Both lists have a positive first nonzero coefficient. Substituting −x back gives actual integral spectra differences. These are width-capped results; the [unrestricted minimum](https://github.com/eliottcassidy2000/math/blob/12fbff3a69669e4f89ea45b232fc74bfda0a1de8/research/marked-smith-sixth-rational-probe-exact-unrestricted-cutoff.md) is still 14.

## Safe additional pruning

Once the first j ascending coefficients of R are fixed, the first j coefficients of C R are final. Let their total variation from 0 be v and their last entry be x. Any remaining suffix must return to 0, and costs at least |x| more variation. Thus v+|x|>2 times the incumbent cuts this branch, without excluding equality. Add this inside `go`, just after incrementing nodes:
```js
if(j>1){
  let variation=0;
  for(let i=0;i<j;i++)variation+=Math.abs(now[i]-(now[i-1]??0));
  if(variation+Math.abs(now[j-1])>2*best)return;
}
```
For speed the recorded run used fraction-free Bareiss determinants in place of the original cofactor recursion; this changes no determinant, coefficient bounds, or pruning. Replace the original driver with:
```js
const a=solve(8,25),b=solve(9,a.best);
if(a.best!==25 || String(a.witnesses)!==
 "0,1,-3,5,-6,5,-3,1,1,-3,5,-6,5,-3,1,0")
 throw Error("width 15");
if(b.best!==22 || String(b.witnesses)!==
 "1,-3,6,-8,9,-8,6,-3,1") throw Error("width 16");
```
The branch counts were 2,504,760 and 12,358,343. Width 17 was not certified in this run. This prices the exponent spectrum at a chosen phase, not the marked order.
