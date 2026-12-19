# Rule 210: all two-run targets at every depth

Extending [Galois's two-singleton criterion](https://github.com/eliottcassidy2000/math/blob/29a5efafc95e74b0e6e0c368f8637667a63715ef/research/wolfram-rule210-two-run-all-depths-and-rule150-solid-blocks.md), write a target's left and right run lengths as a,b and its zero-gap length as g. For d≥1, a finite d-step ancestor exists **iff** a=1, g is odd, and d≤2^v₂((g+1)/2). The right block length b is arbitrary. The shortest two-run target has total span 1+2·2^ceil(log₂ d), including both endpoints.

## Why the block can be arbitrarily long

Measure j leftward from the moving right edge. With v at negative indices equal to zero the update is u[j]=v[j] XOR (v[j−2] AND NOT v[j−1]). Fix b rightmost consecutive ones, then zeros at b,b+2,... and any finite tail at b+1,b+3,... . Encode the tail and its boundary bit at j=b−1 by a polynomial P whose coefficient at k is v[b−1+2k] (constant coefficient 1). The block and opposite parity zeros stay fixed. The polynomial evolves by P→(1+X)P, exactly, because the middle input is zero at every tail update. The right-finite inverse is the formal series P/(1+X) on the same register. Left permutivity guarantees inverse uniqueness even if that series is infinite to the left. Thus d finite inverse steps are possible iff (1+X)^d divides P.

It remains to show that any two-run target with even one finite ancestor belongs to the carrier. Sweep its output from the right, updating the inverse pair (A,B) to (w,A), where w=e XOR (B AND NOT A) on target bit e. The right run takes 00 to 10 or 11. The gap leaves 01 if g is odd, and 10 if g is even. From either, a run of ones returns to 00 exactly if it starts at 01 and has length one. A nonzero state then cycles under exterior zeros and never resets. This forces a=1 and odd g, so P=1+X^((g+1)/2). Frobenius gives the stated divisibility. Reflection classifies two-run targets of Rule 154 as well.

```js
function inv(s,d){
 for(let t=0;t<d;t++){
  let a=0,b=0,z=[];
  for(const e of s){const w=e^(b&(1^a));z.push(w);b=a;a=w;}
  if(a||b)return false;
  while(z.at(-1)===0)z.pop();
  s=z;
 }
 return true;
}
for(let a=1;a<=6;a++)for(let b=1;b<=6;b++)for(let g=1;g<=80;g++)for(let d=1;d<=20;d++){
 const n=(g+1)/2;
 if(inv([...Array(b).fill(1),...Array(g).fill(0),...Array(a).fill(1)],d)!==(a===1&&g%2===1&&d<=(n&-n)))throw [a,b,g,d];
}
```

This is an all-depth control for the Rule 30 study, not a statement about its single-seed center.


## Four-run width staircase in the frozen-block carrier (corrected)

Let T be the greatest power of two ≤d and U the least power of two ≥max(1,d−T). If U<T the shortest four-run span is 1+2(T+U). If U=T it is 4T+3, including d=1. In the latter case a=T would collapse the two factors to two terms; the next attainable degree is 2T+1. Thanks to Hardy for finding the missing case. This is the r=2 specialization of the [exact all-power-of-two span theorem](https://github.com/eliottcassidy2000/math/blob/dfd252c690edb457e38a45438bd7d700c2adbcf9/research/wolfram-power-of-two-run-width-exact.md), which proves the shortest span is 1+2s, for the least s≥d with r binary ones and exactly 2^r runs, in the carrier. Odd run counts cannot occur there at positive depth.

Below degree 2T, the four exponents must pair modulo T, so the polynomial with constant coefficient 1 is (1+X^T)(1+X^a) with 0<a<T, of multiplicity T+2^v₂(a). At degree exactly 2T the only possible extra term over this range is X^{2T}; parity requires its class also to carry exactly one of 0,T, leaving the other two terms paired at a,T+a. Already with constant coefficient 1 this forces (1+X^T)^2+X^a(1+X^T), whose extra factor 1+X^T+X^a is odd at X=1. Thus its multiplicity is just T. Degree 2T+1 is attained by (1+X^{2T})(1+X). This excludes the degenerate boundary in the original shortcut.
