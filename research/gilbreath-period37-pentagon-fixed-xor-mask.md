# A fixed XOR repairs all 37-clock pentagons

For [period-37 pentagons](https://github.com/eliottcassidy2000/math/blob/017f6c026d14d10c517931f61ed7df0e546c5cb6/research/gilbreath-period37-pentagon-lift-types-and-two-sign-bottleneck.md), choose a subset of named colors before seeing a cycle. Return one bit, the XOR of the signs on all edges whose colors are in that subset, counting repeated occurrences. With the color report, this determines the lift type exactly. The least support size is **29 with cyclic order and 67 for unordered bags**. There are **three** minimum cyclic masks and **one** minimum bag mask. The output length is one bit in both cases.

This extends the [quadrilateral mask criterion](https://github.com/eliottcassidy2000/math/blob/d05740dcd8d1f3efe06e5585c7374730790a8ee7/research/gilbreath-period37-quadrilateral-fixed-xor-mask.md) to fibers of more than two placements. For each placement, store one parity per named color. Each pair of opposite lift types in a fiber gives an equation: its differing-color set must meet the fixed mask oddly. Pairs of the same lift type impose no condition. These equations are sufficient because each observed color report and bit value then gives only one type. They are necessary because otherwise an opposite-type pair gives the same bit.

The 54 mixed cyclic pairs give 13 singleton-forced bits. The residual 46 variables have rank 37 and their least weight is 16. The 4,554 mixed bag pairs (4,410 from pairs and 144 from triples) give 67 singleton-forced bits, already covering every color that occurs in any equation. Thus the 14 three-candidate bags requiring two conditional physical reads do not force a second output bit when a fixed coupled read is allowed.

## Exact replay

Use the construction of C in the [switch graph](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md) and the function `pentagons` in the linked pentagon note. Insert this block immediately before its return, where `mixed` contains actual placement records. The census is finite and all operations below are exact.
```js
const audit=mixed.map(M=>{
 const v=(a,x)=>a.w.reduce((h,y,i)=>h^(y===x?a.s[i]:0),0);
 const L=[];
 for(const A of M.values())for(let i=0;i<A.length;i++)
  for(let j=0;j<i;j++)if(A[i].p!==A[j].p)
   L.push([...new Set(A[i].w)].filter(x=>v(A[i],x)!==v(A[j],x)));
 const F=new Set(L.filter(a=>a.length===1).flat());
 const V=[...new Set(L.flat())].filter(x=>!F.has(x)).sort((a,b)=>a-b);
 const B=[];
 const par=x=>{let s=0n;while(x){x&=x-1n;s^=1n;}return s;};
 for(const A of L){
  let r=1n;
  for(const x of A)r^=F.has(x)?1n:(2n<<BigInt(V.indexOf(x)));
  while(r>1n){
   const j=r.toString(2).length-1;
   if(!B[j]){B[j]=r;break;}
   r^=B[j];
  }
  if(r===1n)throw Error("inconsistent");
 }
 const free=V.map((v,i)=>i+1).filter(i=>!B[i]);
 let best=Infinity,count=0;
 for(let k=0;k<2**free.length;k++){
  let x=1n;
  for(const [j,i] of free.entries())if(k>>j&1)x|=1n<<BigInt(i);
  for(let i=1;i<=V.length;i++)
   if(B[i]&&par(B[i]&x))x|=1n<<BigInt(i);
  const w=V.filter((v,i)=>x>>BigInt(i+1)&1n).length;
  if(w<best){best=w;count=0;}
  if(w===best)count++;
 }
 return [L.length,F.size,V.length,B.filter(Boolean).length,best,count];
});
if(JSON.stringify(audit)!=="[[54,13,46,37,16,3],[4554,67,0,0,0,1]]")
 throw Error(JSON.stringify(audit));
```
Across quadrilaterals and pentagons, forgetting cyclic order increases the fixed support penalty from 28 to 38, rather than adding output bits. This is an auxiliary finite readout result, not a prime-gap bound.
