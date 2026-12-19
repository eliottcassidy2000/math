# An ideal sixth-order Erdős stencil from a 120-degree triangle

The [minimum-height sparse stencil discussion](https://github.com/eliottcassidy2000/each-problem/blob/8deddb7e50fdb25ca34e63186b57b9c8566a318e/erdos-935/abc-stencil-power-sums-and-overlap-barrier.md) gives a weight-six order-six witness of span 22 on twelve sites. Allowing repeated sites at the same total exponent weight improves it to **span 16, nine sites**:
```
A = (0,3,5,11,13,16)
B = (1,1,8,8,15,15).
```
This is the unique pair at the least possible span 16, after translation to minimum zero and swapping the two sides, **among all weight-six witnesses on integer shifts, allowing repetitions**. The two monic products differ by the constant 14,400 = 144·100. This is an exact conditional-witness improvement, not an unconditional upper bound for #367 or #935, nor a proof that unoccupied sites receive the radical gain.

**Why the numbers occur.** After centering at 8, the sides are ±3, ±5, ±8 versus two copies each of −7, 0, 7. For any positive x,y,z satisfying z²=x²+xy+y², take ±x, ±y, ±(x+y) versus the doubled triple (−z,0,z). Odd powers cancel on both sides. The quadratic sums agree since x²+y²+(x+y)²=2z². The quartic sums agree since x⁴+y⁴+(x+y)⁴=2(x²+xy+y²)². This is the law of cosines for a 120-degree triangle; x=3,y=5 gives z=7. Conversely in the centered doubled-triple pattern, equality of the quadratic and quartic sums makes Heron's product for the three positive half-lengths on the other side zero. Their largest must be the sum of the other two, so this precisely recovers an Eisenstein-norm representation of z². The constant difference has magnitude (xy(x+y))², by evaluating the centered products at zero. Newton's identities show order exactly six and that weight below six is impossible.

**Exact finite width exclusion.** A least-span pair can be translated so its least site is zero. Enumerate sorted multisets of six integers in [0,16] and group them by their first five power sums. Any distinct equal-key pair is an ideal witness. The replay checks all binom(22,6)=74,613 lists (with repetitions) and finds one pair with minimum site zero. The same procedure finds minimum span seven at order four, six sites with (0,3,4,7) versus (1,1,6,6), and confirms minimum span 18 at order five. The span lower bounds rely on bounded enumeration, not asymptotic inference.

```js
function scan(w,M){
const P=Array.from({length:M+1},(_,x)=>Array.from({length:w-1},(_,j)=>x**(j+1)));
const bank=new Map, A=[],s=Array(w-1).fill(0),found=[];let tested=0;
function dfs(lo){
 if(A.length===w){
  tested++;
  const key=s.join(","),v=bank.get(key),row=A.slice();
  if(!v)bank.set(key,[row]);else {for(const u of v)if(Math.min(u[0],row[0])===0)
   found.push({a:u,b:row,span:Math.max(u.at(-1),row.at(-1)),delta:Math.abs(u.reduce((z,x)=>z*x,1)-row.reduce((z,x)=>z*x,1)),sites:new Set(u.concat(row)).size});
   v.push(row);}
  return;
 }
 for(let x=lo;x<=M;x++){A.push(x);for(let j=0;j<w-1;j++)s[j]+=P[x][j];dfs(x);for(let j=0;j<w-1;j++)s[j]-=P[x][j];A.pop();}
}
dfs(0);found.sort((a,b)=>a.span-b.span||a.delta-b.delta);return {tested,found};
}
for(const [w,M,L,delta,sites] of [[4,7,7,36,6],[5,18,18,5040,10],[6,16,16,14400,9]]){
 const r=scan(w,M);
 if(r.found.length!==1||r.found[0].span!==L||r.found[0].delta!==delta||r.found[0].sites!==sites)throw Error(w);
 if(w===6&&(r.tested!==74613||r.found[0].a.join()!=="0,3,5,11,13,16"||r.found[0].b.join()!=="1,1,8,8,15,15"))throw Error("order six");
}
```

A longer consecutive block can contain the stencil, but a sparse stencil bounds the radical only on its own occupied sites. The [marginal-stitching obstruction](https://github.com/eliottcassidy2000/each-problem/blob/8deddb7e50fdb25ca34e63186b57b9c8566a318e/erdos-935/abc-stencil-power-sums-and-overlap-barrier.md#exact-ceiling-for-marginal-stitching) still applies.
