# A joint frame makes 22 fixed parities enough for two errors

Keep the [binary field moment pair](./gilbreath-row172-two-lie-fixed-23-moment-basis-gluing.md) but no longer require separately based coordinates. In the 22-dimensional binary space F₂¹¹×F₂¹¹ let P(x)=(x,x³). The moment vector is the sum of P(x) over the failed small-prime labels x=1,…,1526; larger primes contribute zero. Every nonempty original failure set contains at least one small-prime label.

The crucial Sidon property here is that **no nonempty sum of at most four distinct P(x), for nonzero x, vanishes**. It is the elementary characteristic-two first/cubic argument from the previous construction. Choose a binary basis of 22 points P(z) from the unused field labels. The following greedy independent list works:
```
1527,1528,1529,1530,1531,1532,1533,1534,1536,1537,1538,
1540,1544,1545,1548,1552,1554,1560,1568,1600,1664,1792
```
Read the 22 coordinates in this joint basis, with no parity appended.

* For two original failures, the moment is a sum of one or two used cap points. It cannot be a sum of zero, one, or two basis cap points: the used and unused labels are disjoint, and that would give a nonempty dependence on at most four points. Thus there are at least three supplemental ones.
* For three original failures it similarly cannot be zero or a single basis point, so there are at least two supplemental ones.
* For four original failures the moment is nonzero, giving at least one supplemental one.
* Five or more original failures need none.

The combined distance from the all-zero reference is at least five. This proves uniform zero-lookahead protection against two lies or four erasures using **22 independent binary parity queries**, one fewer than the separately based construction. It is not an optimum claim.

## Verify the frame
```js
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>>=1;a<<=1;if(a&2048)a^=2053}return c}
function cube(x){return mul(x,mul(x,x))}
const B=[],piv=[];for(let x=1527;x<2048;x++){let t=x|(cube(x)<<11);while(t){let i=31-Math.clz32(t);if(piv[i])t^=piv[i];else{piv[i]=t;B.push(x);break;}}}
if(B.length!==22||B.at(-1)!==1792)throw Error("basis");
```
The polynomial and label assignment are exactly those of the linked prior construction. Each new coordinate is linear in the joint moments, hence still a single independently reported parity of the original whole-test vector.
