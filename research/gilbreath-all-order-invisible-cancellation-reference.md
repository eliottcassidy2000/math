# A frozen reference that cancels every invisible edit over the integers

The [single boundary sign theorem](https://github.com/eliottcassidy2000/math/blob/8045233a0c242ab81b2498073ce0dcf1bcceb687/research/gilbreath-all-boundary-signs-full-mixed-quotient.md) gives full mixed fourth-bit rank for any one boundary mark. There is no extension to arbitrary references: at every dyadic width P=2^d, there are references for which **every mod-four-invisible gate has downstream sum zero as an integer**. Toggling any subset of those gates leaves the entire output coefficient row unchanged, at every digit and every interaction order.

Write S_g for the signed downstream sum excluding the gate's own sign, and Y_g=ε_g S_g including it. Starting at the apex with S=1, propagate backward by summing the two adjacent entries of Y (with zero outside the row). The support of Y modulo 2 is the ordinary Pascal row modulo 2. If a row has S in {0,±1}, choose the gate signs so Y alternates +1,−1 along each contiguous nonzero run. Each adjacent sum is now 0 or ±1, and is 0 precisely at an even Pascal entry in the next row. This inductively constructs the exact cancellation reference. The last row of edge sums at dyadic width has no zeros, since all entries of Pascal row P−1 are odd. Choosing the positive start of each run in all gate rows even yields terminal coefficient row (1,…,1), since row P−2 has only singleton runs.

For an arbitrary subset of invisible edits expand each affected path's sign multiplier as a product of factors (1−2). Every nonconstant term identifies a nonempty chain of edited gates. At the last gate in that chain its downstream sum factors out and is zero. This is an integer identity; it does not merely show the pairwise differences vanish modulo 16.

## Exact number of complete-cancellation references

The alternating condition is also necessary for all invisible downstream sums to be exactly zero: proceeding backward, an adjacent nonzero pair lies above an invisible entry on the next row, so its two signs must be opposite. At every such step the remaining entries have absolute value one. In the final gate row at dyadic width all runs are singletons, so the necessity argument does not impose a condition at any source position where there is no gate.

Therefore each nonzero run in each gate row contributes one freely chosen starting sign, and each invisible gate contributes one arbitrary sign of its own. Pascal row n has 2^(wt(n)−t(n)) nonzero runs, with t(n) the number of trailing binary ones. Summed over n=0,…,P−1 this is (3^d+1)/2 by splitting n into odd and even. Gate rows omit n=P−1, which contributes one run. They contain 3^d−P visible gates in total. The exact number of cancellation references, out of 2^(P(P−1)/2) references, is thus
```
2^((P(P+1)−3^d−1)/2).
```
At width 8 the density is 1/64. The construction is in frozen signed linear transport; neither the full-rank theorem nor this zero-rank example decides which references occur on consecutive prime gaps.

## Replay

The construction below checks the stronger integer property directly at widths 8 through 1024. It aborts if an entry leaves {0,±1} or if the dyadic source row is not a sign vector; ordinary Pascal parity identifies precisely the zero set.
```js
const build = P=>{
  let Y=[1], negatives=[],zero=0;
  for(let u=P-1;u>=1;u--){
    const S=u===P-1?[1]:Array.from({length:P-u},(_,i)=>(Y[i-1]??0)+(Y[i]??0));
    let prev=0;
    Y=S.map((s,i)=>{
      if(s===0){prev=0;zero++;return 0}
      if(Math.abs(s)!==1)throw [P,u,i,s]
      const z=prev?-prev:1;prev=z;
      if(z!==s)negatives.push([u,i]);return z;
    });
  }
  const row=Array.from({length:P},(_,i)=>(Y[i-1]??0)+(Y[i]??0));
  if(row.some(s=>Math.abs(s)!==1))throw [P,row];
  return {negative:negatives,zero,row};
};
for(let P=8;P<=1024;P*=2) build(P);
```
