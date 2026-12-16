# The two named coverage banks uniquely determine the cross-packet graph

In the hypothetical [90-site Moore-57 equality layout](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md), fix the two named five-packet incidence matrices and both separate coverage banks. **No hidden cross-packet trade is possible.** This combines the [same-sign two-step veto](https://github.com/eliottcassidy2000/math/blob/8523bdbf97f1bd6517e1c60c36e009e4d196213c/research/moore57-support90-cross-packet-hidden-trade-44.md) with the [joint packet second moment](https://github.com/eliottcassidy2000/math/blob/365ba28865c781ffd144f133a03d05fd17b8f76e/research/moore57-support90-joint-signed-packet-second-moment.md). The two bounds go in opposite directions: the first requires both affected shores to have at least 44 packets, while the second forbids that many packets of same-sign degree at least two on both shores. This is conditional reconstruction with labeled input, not bare-grid reconstruction or a proof of existence/nonexistence.

## Lower bound: at least 44 packets on each shore

If the cross-packet matrix changes, each affected packet loses and gains at least five neighbors: the removed and added five-sets have the same union, and distinct five-sets intersect in at most one address. Its old cross degree is at least five, and its old within-sign degree is at least two.

For completeness, only the bound of 50 (rather than 49) same-sign edges per full bank is needed in the [two-step veto](https://github.com/eliottcassidy2000/math/blob/8523bdbf97f1bd6517e1c60c36e009e4d196213c/research/moore57-support90-cross-packet-hidden-trade-44.md). For a smaller affected shore of size k, write 5k=45q+r. At least 45 C(q,2)+rq pairs already share a support anchor. At least e=max(0,2k−50) pairs are adjacent within the shore. At least max(0,2e−k) additional pairs already have a common within-shore packet neighbor. These forbidden types are disjoint by girth five. The remaining pairs must supply at least 10k lost-neighbor pairs through the other shore, all distinct. The short replay rules this out for every k≤43 (at k=43, 428 available versus 430 needed).

## Upper bound: both shores cannot reach 44

Retain t, the sum of within-sign degrees on either full shore. Their sums are equal by the signed edge identity. As in the [second-moment proof](https://github.com/eliottcassidy2000/math/blob/365ba28865c781ffd144f133a03d05fd17b8f76e/research/moore57-support90-joint-signed-packet-second-moment.md), R has 2,025 two-packets, Z has 955 zero-packets, and p counts the neighbors of one sign at an outside common site. The exact equations are
```
sum_R p = 2700−5t,    sum_Z p = 1710+3t,
sum_five s² + sum_R p² + sum_Z p² + 7t = 7830.
```
For every integer x, x²≥3x−2 and x²≥5x−6; these follow by factoring the difference as (x−1)(x−2) and (x−2)(x−3). Apply those bounds on R and Z, respectively. Their combined contribution to the second moment is at least 6870, **with the t dependence cancelling**. Each affected packet has s²≥s+2 because s≥2; every other packet has s²≥s. With affected shore sizes k and l this gives
```
7830 ≥ 6870 + 9t + 2(k+l),
t ≥ 2 max(k,l).
```
If k,l≥44 the right side is at least 7838, a contradiction. Thus no trade survives at any size.

```js
const C=k=>k*(k-1)/2;
for(let k=1;k<=43;k++){
 const q=Math.floor(5*k/45),r=5*k%45,e=Math.max(0,2*k-50);
 const cap=C(k)-45*C(q)-r*q-e-Math.max(0,2*e-k);
 if(cap>=10*k)throw Error([k,cap]);
 if(k===43&&cap!==428)throw Error(cap);
}
if(6870+9*88+2*88!==7838)throw Error("moment boundary");
```
