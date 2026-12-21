# Target recognition costs less than identifying a whole wheel anchor

[Weil's indexed-anchor audit](https://github.com/eliottcassidy2000/math/blob/47384c3d62a71eb4f7e9844b5bc1f9d71a718c94/research/weil-gilbreath-indexed-anchor-optimal-single-fault-parity-reads.md) identifies any permitted candidate. In the [peak repair](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js), the useful question is only whether the anchor equals one predeclared value. A no verdict sends the computation back to the unmodified wheel, so no other value needs identification.

Use fixed XOR-of-binary-digit replies and let d=2f+e+1 for f wrong replies and e erasures. The exact recognition threshold is that the target codeword is distance at least d from every other one; different rivals may have identical codewords. If a rival has distance at most 2f+e, erase up to e differing replies and split the residual differences between the two error budgets. Conversely disjoint fault balls give a correct recognition decoder: accept iff the nonerased replies are within f of the target word.

At rank 968185 the target is 14957633. XOR differences to the other three candidates, shifted down two places, are 17,19,5. The third binary place alone distinguishes the target from every rival. Thus the optimal reply count is d, and for one wrong reply, three distinct physical masks are 4,36,80. This uses separate replies and does not presume protection against an erroneous underlying shared raw digit.

At rank 968191 the target is 14957809. In the order 14957729,14957737,14957741,14957801,14957821, the shifted XOR differences are 20,22,23,6,3. Their unique dependency is 20 XOR 23 XOR 3=0. Each linear reply therefore differs from the target at **at most two** out of those three rivals. The sum of their distances is at least 3d, so every bank has at least ceil(3d/2) replies. Conversely all five-bit signatures satisfying that dependency can be realized, because the five differences have rank four. Choose replies that differ on both independent rivals and on exactly two of the dependent three; distribute the one omitted rival as evenly as possible. With ceil(3d/2) replies each rival is separated at least d times. For one wrong reply the distinct masks 8,40,20,52,16 give distances 3,5,3,5,4 respectively.

These yield **3 and 5** fixed replies for targeted recognition, versus 5 and 6 for full identification with one error. The general formula counts reply slots (repetition is allowed if a larger fault budget exhausts distinct masks). No go/no-go classification is inferred from the prime wheel alone; this only protects a chosen extra observation. Coordinate faults, correlated errors across replies, and the width when the target is rejected are different models.

```js
const assert=require('node:assert/strict');
const parity=v=>{let q=0;while(v){v&=v-1;q^=1;}return q;};
const verify=(d,ms)=>d.map(v=>ms.reduce((n,m)=>n+parity((v<<2)&m),0));
assert.deepEqual(verify([17,19,5],[4,36,80]),[3,3,3]);
assert.deepEqual(verify([20,22,23,6,3],[8,40,20,52,16]),[3,5,3,5,4]);
for(let n=1;n<=40;n++) {
  let N=Math.ceil(3*n/2),masks=Array.from({length:N},(_,i)=>[8,20,16][i%3]);
  assert(Math.min(...verify([20,22,23,6,3],masks))>=n);
}
```
