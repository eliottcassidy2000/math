# An exact cubic top-moment census for the ternary cover in Erdős #600

[Euclid's quartic elimination](https://github.com/eliottcassidy2000/abstract-structures/blob/a0d3eb6a17d8e9c0e32aa0667d2e1c68300497e1/mechanisms/euclid-erdos600-arbitrary-ternary-degree-three-reduction.md) leaves the degree-three case. The highest remaining second-moment equations allow **exactly 1,633,689** of the **94,143,178,827** cubic leading classes. Their six-dimensional common radical accounts for a factor 729: the compressed 17-dimensional model has precisely **2,241** zeros. This prunes only the leading layer and does not establish that any nonzero cubic class lifts or that the trap is impossible.

Use the degree-three quotient chart of the [quartic census replay](https://github.com/eliottcassidy2000/math/commit/e341142345c693761a57b4d350cccf8ef8844938). Its top graded piece has dimension 23. For each of 30 unoriented nonsingular displacements, multiply the second moment by each of the ten degree-two monomials and sum over all start points in F₃⁴. Products involving any lower coefficient have degree at most five, which contributes zero after weighting: each monomial of degree <8 sums to zero on F₃⁴. Thus these are 300 homogeneous quadratics in the 23 cubic coordinates only. Gauge adds a common endpoint shift to every route; flatness of the first moment keeps the second moment invariant. As this weighted sum picks out degree six, lower chart choices cannot change it.

The 300 symmetric matrices span a 20-dimensional space (the first 20 are independent in the replay order). Stacking a basis yields rank 17, hence the common radical has dimension six. Choose the standard coordinate vectors at the 17 pivot columns as a complement. Their images under the stacked matrix are independent, which is exactly the condition for a complement to its kernel. A quadratic form in odd characteristic is constant along a translate of its radical; therefore every simultaneous zero on the complement gives 3⁶ zeros in the full chart.

The exhaustive check splits the complement into blocks of dimensions 8,4,5. Each pair of blocks contributes its precomputed mixed term, and each single block contributes its own quadratic value. This enumerates all 3¹⁷ assignments once, storing the 20 simultaneous F₃ values in two disjoint 32-bit masks. The exact equality test uses one mask for value 1 and one for value 2; negation swaps the masks. No floating point or probabilistic rejection is used. The surviving complement points, not arbitrary combinations of cubic monomials, are the candidates for the next degree.

## Replay extension

Append this block to the quartic census replay in the same scope. It uses its existing `setup`, `V`, `mod` and `makePivot`. The 17-dimensional exact enumeration may take around a minute depending on the JavaScript runtime.
```js
{
const T=setup(3).tables;
const W=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)W.push(V.map(v=>v[i]*v[j]%3));
const all=T.flatMap(tab=>W.map(w=>{
 const a=Array.from({length:23},()=>Array(23).fill(0));
 for(let x=0;x<81;x++)if(w[x])for(const r of tab[x])for(let i=0;i<23;i++)if(r[i])for(let j=i;j<23;j++)a[i][j]+=w[x]*r[i]*r[j];
 return a.map((r,i)=>r.map((z,j)=>mod(j<i?a[j][i]:z)));
}));
const formBasis=makePivot();
const Ms=all.filter(mat=>{let a=0n,b=0n;mat.flat().forEach((z,i)=>{if(z===1)a|=1n<<BigInt(i);if(z===2)b|=1n<<BigInt(i);});return formBasis.push([a,b]);});
if(Ms.length!==20)throw Error("form rank");

const n=23,md=x=>(x%3+3)%3;
const rem=Ms.flat().map(r=>r.slice()), J=[];
for(let j=0,k=0;j<n;j++){let i=k;while(i<rem.length&&!rem[i][j])i++;if(i===rem.length)continue;J.push(j);[rem[i],rem[k]]=[rem[k],rem[i]];for(i=k+1;i<rem.length;i++){const q=rem[i][j]*rem[k][j];if(q)for(let h=j;h<n;h++)rem[i][h]=md(rem[i][h]-q*rem[k][h]);}k++;}
if(J.length!==17)throw Error("dimension");
const A=Ms.map(m=>J.map(i=>J.map(j=>m[i][j])));
const make=(a,b)=>Array.from({length:3**(b-a)},(_,i)=>Array.from({length:b-a},(_,j)=>Math.floor(i/3**j)%3));
const X=make(0,8),Y=make(8,12),Z=make(12,17);
const pack=v=>{let a=0,b=0;for(let i=0;i<v.length;i++){if(v[i]===1)a|=1<<i;if(v[i]===2)b|=1<<i;}return [a,b];};
const add=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const quad=(t,i)=>pack(A.map(m=>md(t.reduce((s,u,j)=>s+t.reduce((q,v,k)=>q+u*v*m[i+j][i+k],0),0))));
const left=(u,a,b,s)=>A.map(m=>Array.from({length:s},(_,i)=>md(u.reduce((z,v,j)=>z+2*v*m[a+j][b+i],0))));
const cross=(L,v)=>pack(L.map(r=>md(r.reduce((s,t,i)=>s+t*v[i],0))));
const QX=X.map(x=>quad(x,0)),QY=Y.map(x=>quad(x,8)),QZ=Z.map(x=>quad(x,12));
const right=Y.map((y,i)=>{const L=left(y,8,12,5);return Z.map((z,j)=>add(add(QY[i],QZ[j]),cross(L,z)));});
let count=0;const survivors=[];
for(let i=0;i<X.length;i++){
 const L=left(X[i],0,8,4),R=left(X[i],0,12,5);
 const rz=Z.map(z=>cross(R,z));
 for(let y=0;y<Y.length;y++){
  const [a,b]=add(QX[i],cross(L,Y[y])),q=right[y];
  for(let z=0;z<Z.length;z++){
   const [c,d]=rz[z], [e,f]=q[z];
   // Adding the first pair to the second must give negation of the third.
   const s=((~(a|b))&c)|(a&(~(c|d)))|(b&d);
   const t=((~(a|b))&d)|(b&(~(c|d)))|(a&c);
   if(s===f&&t===e){count++;if(survivors.length<10)survivors.push([...X[i],...Y[y],...Z[z]]);}
  }
 }
}
const out={pivotColumns:J,count,fullCount:729*count,survivors};

if(out.count!==2241)throw Error("census mismatch");console.log(out);
}
```
