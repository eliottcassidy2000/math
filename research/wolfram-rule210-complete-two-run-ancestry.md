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
