# A locally fair Gilbreath tape with an exactly zero deep strip

The [sixteen-sign cube statistic](https://github.com/eliottcassidy2000/math/blob/6faca1e258b64c4a10a01b4c0c61fb35f989b456/research/littlewood-gilbreath-three-cube-prime-odd-budget.md) buys a cubic-log driver budget when its odd fraction is bounded away from zero. The [shared-guard construction](https://github.com/eliottcassidy2000/math/blob/fdd02837afdb35209193c5930b7b57afcb19d02c/research/gilbreath-two-term-growth-with-polylog-local-normality.md) gives an exact separation at the same marked endpoint as a synthetic first failure. There the cube statistic is not merely small: **every available face is even** for every dyadic width from a coding period of order log n/log log n up to n/8. In fact there is a single contiguous strip of zero driver parities through depth floor(n/4), including non-dyadic depths. Raw and shallow local word counts still meet the growing-width normality theorem, and the two-term growth is unchanged.

## Cancellation lemma

Suppose the newest D raw gap parities are periodic with period A=2^a. Index them backwards x₀,…,x_(D−1). The right-edge control at depth t has parity

    c_t = XOR_{r subset t} x_r.

For A≤t<D, choose any bit b≥a set in t. Pair every submask lacking that bit with the submask obtained by adding 2^b. Their indices differ by a multiple of A, both are in [0,t], and hence they cancel. Thus c_t=0 on the whole strip A≤t<D; this assertion is independent of all earlier raw values. It asserts zero parity, not zero integer height outside a binary region. Also for every dyadic P≥A with 2P≤D, x_r=x_(P+r) at every position of the two newest P-blocks. Every face of their difference is identically zero, of any order.

## Applying it at the marked failing edge

Use the old endpoint n=2^(m_j+1)−1+R in the linked construction, immediately before inserting the pulse. Ramp j and its guards end at 2^m_j + O(R+C+J_j); the next ramp is well beyond n. The newest D≥floor(n/3) gaps are thus entirely interior to one constant plateau, whose half-gap before site modulation is H_j and whose band-period is A=P_h. This is an exact period for the raw parity, since

    x_i = (H_j mod 2) XOR y_i XOR y_(i+1)

on the plateau and the built-in guard is a periodic part of y. Therefore the entire asserted strip and cube band vanish. Any dyadic P of order n^θ for fixed 0<θ<1 lies in that width interval for sufficiently late first failures. All claims refer to the pre-pulse endpoint. No contradiction with the finite positive cube counts on *actual consecutive primes* follows: local raw word counts, the wheel, and the two-term asymptotic do not capture the alignment at prime rank. This is another [marked first-hit shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md), now with exact aligned cancellation.

## Replay

Checks all 7,608 dyadic-period/binary-word combinations with period at most eight and old suffix length up to 34, including arbitrary unrelated earlier bits.

```js
let tests=0;
for(const A of [1,2,4,8])for(let word=0;word<2**A;word++)
 for(let D=A;D<=34;D++){
  const x=Uint8Array.from({length:64},(_,i)=>i<D?(word>>(i%A))&1:(word+i*7)%13<5);
  for(let b=1;b<64;b*=2)for(let t=0;t<64;t++)if(t&b)x[t]^=x[t^b];
  for(let t=A;t<D;t++)if(x[t])throw Error("period cancellation");
  tests++;
 }
console.log(tests);
```
