# Exactly three lift types if the output grid can change

In the [four-type half-grid theorem](https://github.com/eliottcassidy2000/math/blob/4614f261af4058ff574e03f1d20027bfb581ebcb/research/gilbreath-four-lift-alphabet-two-seeds-all-orders.md), four types are necessary to keep two half-grid bits at all odd orders. If an integer-grid pair is also acceptable, exactly three types suffice: F0,F2,F5.

Their squared factors give (F0 F2 F5)^2=a^2 S^4 Phi^2, so F0 F2 F5=a S² Phi is entirely on the integer grid. Pad this core by F0 pairs at any odd order m≥3. The usual R subtraction can then leave S, two integer-grid bits. Order one uses F0 to leave two half-grid bits. Even orders still use the integer-grid construction.

The following exhaustive check proves that every two-type alphabet fails at some odd order at most 9. A half-grid weight of one cannot occur, since the half part is divisible by S=1+a. Thus we only test weights zero and two.

```js
const F=Array.from({length:8},(_,i)=>10n^BigInt((i&1)|((i&2)<<1)|((i&4)<<2)));
function mul(a,b){let c=0n;while(b){if(b&1n)c^=a;b>>=1n;a<<=1n;}return c;}
function works(m,i,j){
 for(let k=0;k<=m;k++){
  let x=1n;
  for(let s=0;s<m;s++)x=mul(x,F[s<k?i:j]);
  x^=x<<2n;
  let w=0;
  for(let t=1n;x>>t;t+=2n)w+=Number((x>>t)&1n);
  if(w===0||w===2)return true;
 }
 return false;
}
let max=0;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 let m=1;while(m<=9&&works(m,i,j))m+=2;
 max=Math.max(max,m);
}
if(max!==9)throw Error(max);
```

Thus one additional lift type is the exact cost of insisting that the two output bits stay on the half-grid. Both results stay within the original formal read and time budgets and leave the late prime-specific forcing unbounded.
