# Depth-nine unit deficit: exact at every integer cap

For an integer depth-nine adjacent absolute-difference cone with base in [0,M] and apex M−1, the largest possible smaller endpoint distance to {0,M} is **min(4,floor(M/2))**, for every positive integer M. This fills in the small caps omitted from [Cauchy's table](https://github.com/eliottcassidy2000/math/blob/cdff463c0251917fc5a90e0948fee3a308fe04f3/research/cauchy-gilbreath-unit-deficit-exact-balanced-endpoints.md).

The [sitewise transport theorem](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md) gives cap invariance above 70+2·35=140. Thus use Cauchy's linked exhaustive reverse replay (replace the original result assertions and witness loop with this driver):
```js
let histories = 0;
for (let M=1; M<=141; M++) {
  const {best,count}=replay(M,9);
  if (best[9]!==Math.min(4,Math.floor(M/2))) throw Error(M);
  histories+=count[9];
}
if (histories!==1396364) throw Error(histories);
```
At M=141 there are 10,312 reflected marked histories; all larger caps transfer from this one. The replay follows the larger parent backward; its placement and excess over its child determine the adjacent sibling. All remaining parents are solved as inward ± child, restricted to [0,M]. Reflection and deletion of duplicate zero-child choices do not remove any value of the endpoint objective.

There is no exceptional cap band between the geometric ceiling and the stable integer ceiling. This is a unit-deficit integer result, not a bound for higher-deficit or consecutive-prime cones.