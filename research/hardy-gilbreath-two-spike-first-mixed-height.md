# Two-spike Gilbreath cones: touch time versus first new mixed height

Start with zero everywhere except positive heights A≤B at two sites separated by b≥1. Write q=2^v₂(b). The first shared cone is at row b, but every value before row b+q is still in {0,A,B,B−A}. At row **b+q**, the only additional possible value is **|B−2A|**, and it occurs. Thus this is the exact first row outside the four-value alphabet unless B/A is 1, 3/2, 2, or 3 (where the expression is already in the alphabet). For exceptional ratios the claim is not that the alphabet remains closed forever.

## Proof

Use [Hadamard's exact dyadic block renormalization](https://github.com/eliottcassidy2000/math/blob/9bd2438155db846923371d7c606c0d4c0d25165f/research/hadamard-gilbreath-exact-integer-dyadic-block-renormalization.md). At row q−1 each independent impulse is solid across q positions by the binary Pascal row; their starts differ by a multiple of q. On the zero-padded tape this is the width-q repetition of a two-impulse tape at coarse distance k=b/q, which is odd. Whole q-row steps now commute with repetition. At intermediate rows the nonzero heights are copied from one-step coarse seam magnitudes, never combined again within that block.

Before coarse row k the cones are disjoint. At coarse row k they have just one common cell, with height B−A. Its immediate neighbors have heights A and B, because at those cells only one impulse contributes and the relevant Pascal coefficient is k, odd. At coarse row k+1 the two differences next to the shared cell are |B−2A| and A. All other cells still read a single impulse. The first exposure of those coarse row-(k+1) seam magnitudes occurs at the first fine fold after coarse row k, namely (q−1)+kq+1=b+q, not after a whole further block. The ratio exceptions follow by solving |B−2A|∈{0,A,B,B−A}. Sufficient zero padding keeps the argument away from finite ends.

This is a local magnitude computation. In a Gilbreath seed certificate it distinguishes the first overlap of two isolated changes from the first new mixed height, but an arbitrary nonzero background need not follow this two-impulse law.

```js
const allowed=new Set([0,101,119,18]);let checks=0;
for(let b=1;b<=192;b++){
 const q=b&-b;
 let a=new Int16Array(6*b+9);a[2*b+2]=101;a[3*b+2]=119;
 for(let r=0;r<=b+q;r++){
  const bad=a.some(x=>!allowed.has(x));if(bad!==(r===b+q))throw Error([b,r]);
  if(bad&&!a.includes(83))throw Error("value");
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));checks++;
 }
}
if(checks!==19552)throw Error(checks);
```
