# One raw width-25 cut reduces the time-share bound to 6/25

Add the [58-sample raw obstruction](https://github.com/eliottcassidy2000/math/blob/c106b89956b81cb4c304a46bd1d2be05aac38169/research/rule30-width25-minimal-common-58-sample-cut.md) as gap factor `34111341413411341` to the [prior width-23 product with all width-24 cuts](https://github.com/eliottcassidy2000/math/blob/9e91ef717d0b6f64a3fcbc8a71daf7f119e101bc/research/hadamard-rule30-width23-product-with-all-width24-forbidden-rotations.md). The new product contains **10,315 states and 18,769 edges**. On every interval of an actual width-25 alternating-center strip, the new certificate gives
```
50K − 3L ≤ 266,
```
where K counts three-zero gaps and L is elapsed zero-phase sample intervals. Thus their limiting elapsed-time share is at most **6/25**, improving 20/83. The new gap-count ratio remains 5/26 in this product. Neither rate is asserted sharp in the exact width-25 strip.

The old time weight 83K−5L now has **no tight recurrent cycle**, whereas the gap weight 26K−5m retains a 26-edge cycle, for example `41134111341413411342441413`. The new time weight has a 16-edge critical cycle `1341113414111341`; it contains 3 three-zero gaps in 50 samples, showing exactness in this graph. Checking its true width-25 lift is a separate test.

## Integer replay

In the linked product replay, keep all 14 phase cuts and the five follow-up cuts. Before constructing the prefix tracker, add:
~~~js
bans.push("34111341413411341");
~~~
Expect 10315 reachable product vertices and 18769 valid edges. To use the original certificate function on this product, pass D as a parameter and replace that function's internal references to E by D (E is the bare width-23 graph in the replay). Then test the following:
~~~js
const g=cert(26,5,0,D),t=cert(50,3,1,D);
if(!g||!t||g.peak!==147||t.peak!==266||g.tight!==26||t.tight!==16)
 throw Error(JSON.stringify({g,t}));
~~~
The maximum-path relaxation from all-zero origins verifies the weight inequality for every edge; telescoping proves the finite allowances from any reachable product start. Each displayed return word can be checked by starting from the reported base state and applying its labels once, requiring the same final state and score zero. The result is conditional on alternation and does not settle the singleton's center.