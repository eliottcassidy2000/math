# Ten wheels support exactly 36 crown rows at two directed witnesses

The [exact nine-wheel capacity](https://github.com/eliottcassidy2000/math/blob/ff249e887fd781935c0b206fa8ae1ec9ab691304/research/gilbreath-crown-two-witnesses-sharp-nine-bit-capacity.md) is 18, even with mixed weights. Its ten-wheel construction gives 31. The sharp ten-wheel capacity is **36**, and the full 36-row bank can be taken from the small Witt design on 11 points, equivalently from the ternary Golay code. Thus ten is the exact prime budget for every crown size from 19 through 36, within the disjoint-tile compiler.

The condition on two distinct rows A,B of a k-bit bank is |A\B|≥2 and |B\A|≥2. Fix one coordinate. The rows containing it, with it deleted, still give a valid nine-bit bank, and so do the rows missing it. Each has at most 18 rows, giving 36 overall. This bound does not require uniform weights or balanced cuts.

For attainment, start with the classical Witt 4-(11,5,1) design. Its 66 blocks have pairwise intersection at most three. The fixed deleted point lies on C(10,3)/C(4,3)=30 blocks. Keep the remaining 36; these are five-subsets on ten coordinates, with at least two witnesses in each direction. One reference for the design and its Golay construction is [Brouwer, The Witt designs, Golay codes and Mathieu groups](https://aeb.win.tue.nl/2WF02/Witt.pdf). The replay below explicitly builds and checks the bank, so its use does not require any design existence oracle.

The same design also gives a 66-row eleven-wheel bank by keeping all the blocks. A general bound there is 71: remove one element at a time from every row. The resulting lower shadow is an antichain of distinct sets since comparable deletions from two rows would give a directed difference at most one. The analogous upper shadow is also an antichain. Adding their Lubell inequalities gives Σ_A (k+2)/C(k,|A|)≤2. For k=11 this is at most floor(2 C(11,5)/13)=71 rows. The exact eleven-wheel capacity is not claimed here.

## Replay

Use all degree-at-most-five multiples over F_3 of the polynomial 2+X²+2X³+X⁴+X⁵, and retain distinct weight-five supports. The verifier checks all pairwise directed differences and the deletion count.

```js
function witt(){
 const A=[2,0,1,2,1,1],B=new Set();
 for(let c=1;c<729;c++){
  let d=c,V=Array(11).fill(0);
  for(let i=0;i<6;i++,d=Math.floor(d/3))for(let j=0;j<6;j++)V[i+j]=(V[i+j]+(d%3)*A[j])%3;
  const sig=V.reduce((a,b,i)=>a+(b?1<<i:0),0);
  if(V.filter(Boolean).length===5)B.add(sig);
 }
 return [...B].sort((a,b)=>a-b);
}
function wt(x){let r=0;for(;x;x&=x-1)r++;return r;}
const B=witt(), C=B.filter(a=>(a>>10)===0);
if(B.length!==66||C.length!==36)throw Error('block count');
for(let i=0;i<B.length;i++)for(let j=0;j<i;j++)
 if(Math.min(wt(B[i]&~B[j]),wt(B[j]&~B[i]))<2)throw Error('bad witness');
console.log(C);
```

This is a finite compiler result, not a statement about consecutive prime gaps.
