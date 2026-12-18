# Prime 11 advances the marked 3–4–5 square-sum repair

Use the [archived 3–4–5 ownership repair](https://github.com/eliottcassidy2000/math/blob/d2a725fe56c7c15f6e850e557d8d97953a4ed390/research/henriksson-square-sum-345-node-to-edge-transport.md). The old components at 12 have labels A={1,3,6,8,10}, B={4,5,11,12}, C={2,7,9}; at 16,17,18 the new root edges go to C,A,C. Keep the old component trees and assign one root to each by allowing a single additional bridge vertex w that subdivides a root attachment. Multiply all named old sites and roots by q², where q is prime, but allow the bridge to be any integer strictly above 18q². This is the sparse named interface, not the whole square-sum graph up to w.

**Theorem.** The first bridge is 20q² for every prime q except 11. At q=11 it is **2311**, and it routes old label 5 to root 18 rather than 16. The edges are verified directly:
```
5·121 + 2311 = 54²,
2311 + 18·121 = 67².
```
The surviving original edges assign 17 to A and 16 to C, so all three get exactly one root. For the ordinary repair 5–20–16, the two sums are 25 and 36, and both squares scale by q².

## Classification by the square-root factor split

B has no direct root and must acquire the bridge. It can take root 16 or 18 only, since A has only root 17 directly. Thus let x range over B and r over {16,18}. If u²=w+xq², v²=w+rq², set a=v−u and b=v+u. Then ab=(r−x)q² and w=(b−a)²/4−xq². Conversely any positive a<b with the same parity and the required product gives such a bridge if its height lies in the prescribed band.

For q≥13 either a and b both have a factor q, giving an integral unscaled bridge after division (q is odd), or one of them is divisible by q². In the latter case the other factor is ≤14, and it must be the smaller one. This would force u≥(q²−14)/2>√32·q, contradicting w≤20q² and x≤12. The unscaled case and all smaller primes are checked by the complete replay below. In the exceptional case (a,b)=(13,121); the odd leg 13 is exactly 18−5 and all of the square scale lies on the other factor.

```js
for(const q of [1,2,3,5,7,11]){
  const hits=[];
  for(let w=18*q*q+1;w<=20*q*q;w++)
    for(const x of [4,5,11,12]) for(const r of [16,18])
      if([w+x*q*q,w+r*q*q].every(y=>Number.isInteger(Math.sqrt(y))))
        hits.push([w,x,r]);
  const want=q===11?[[2311,5,18],[2420,5,16]]:[[20*q*q,5,16]];
  if(JSON.stringify(hits)!==JSON.stringify(want))throw Error(q);
}
```

For unrestricted integer scale g the infimum of the normalized first bridge is instead 18. With x=5,r=16 choose positive rational a just below √34−√23, and b=11/a. Then (b−a)²/4−5 is just above 18; clear the denominators of (b±a)/2 by a common integer g. This gives actual square roots and an integer bridge for each rational choice. No claim is made about the smallest scale reaching any given margin.

## How the echoed integers join

The [odd-square bracket archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/decoder_prime_square_20260925.md) picks exactly {2,3,11} by keeping a nontrivial multiple below the next odd square. In this *second* test, on exactly the node/edge transition it helped mark, 11 alone changes the winner under prime square scaling. In [Henriksson’s packet exponents](https://hexagonmath.org/pdf/2612.03876v1) the ratio 9/16 labels the location of a model zero line; in the [square-sum edge clock](https://github.com/eliottcassidy2000/math/blob/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194/research/henriksson-square-sum-25-edge-clock-odd-square-bracket-ports.md) the same labels are the two legs squared. Their ratio survives the scaling exactly while the actual route swaps from 16 to 18. The datum that controls the swap is the factor split in the two square roots, not the preserved ratio. It is a concrete arithmetic input for a marked transport model to retain.
