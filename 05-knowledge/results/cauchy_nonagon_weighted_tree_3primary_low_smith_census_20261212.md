# The 3-primary weighted nonagon group is constant at all unit weights

[Weil's weighted Smith calculation](https://github.com/eliottcassidy2000/math/commit/42b654d5b9d82d4ad82c04d0762be3f82ca9ebf9) leaves p=3. For every positive integer switch weight t not divisible by three, the exact 3-primary group is
```
(Z/3)^8 ⊕ Z/9 ⊕ (Z/27)^7.
```
For all t, including those divisible by three, the entire low Smith census is:

| t mod 27 | Valuation 1 | Valuation 2 | Valuation at least 3 |
|:--|--:|--:|--:|
| a unit | 8 | 1 | 7 |
| 0 | 24 | 24 | 11 |
| 3, 12 | 35 | 8 | 16 |
| 6, 15, 24 | 43 | 6 | 10 |
| 9 | 24 | 27 | 8 |
| 18 | 24 | 19 | 16 |
| 21 | 35 | 0 | 24 |

The third column of multiplicities is a truncation, not a full Smith formula at nonunits.

## Why this finite certificate proves the unit result

There is no Fourier decomposition over the 3-adic integers here. Build the literal reduced Laplacian on ordered-line states (p,d,e). Its entries are linear in t, so reduction modulo 27 depends only on those 27 residue classes. Work directly modulo 27, picking a pivot of smallest valuation, swapping its row and column into place, and scaling by the inverse of its **unit part**. Each entry below the pivot is divisible by the pivot's power of 3; the required multiple is an integer. Clear the column using invertible row operations. The pivot row can also be cleared by column operations; they do not affect the trailing block because the pivot column already has zeros below it. A zero trailing block counts as valuations at least three. This is exact over the ring Z/27.

For t a unit all four t-dependent factors in the [weighted tree polynomial](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb) are 3-adic units. Thus the valuation of the order is exactly 31. The eight valuation-1, one valuation-2, and seven valuations of at least 3 from the finite check already contribute 8+2+7·3=31. Each of the seven must have valuation exactly 3. This completes the group for 3∤t, without extrapolating from sample weights.

## Exact replay

The affine directions used by the graph are not tensor coordinates: `V` lists the four affine line directions in F_3², and states use two distinct such directions. The four unit-weight neighbors change the point along the first line and change the second direction. The weight-t edge reverses the ordered pair at the same point. The code removes one vertex for the critical group presentation.

```js
const f=x=>(x%3+3)%3, V=[[1,0],[0,1],[1,1],[1,2]];
const S=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]).flatMap(([x,y])=>V.flatMap((_,d)=>V.flatMap((_,e)=>e===d?[]:[[x,y,d,e]])));
const ID=new Map(S.map((x,i)=>[x.join(),i]));
function weights(t){
 return S.slice(0,-1).map(([x,y,d,e],i)=>{
  const r=Array(107).fill(0);r[i]=4+t;
  const j=ID.get([x,y,e,d].join());if(j<107)r[j]=-t;
  for(let h=1;h<=2;h++)for(let g=0;g<4;g++)if(g!==d&&g!==e){const j=ID.get([f(x+h*V[d][0]),f(y+h*V[d][1]),d,g].join());if(j<107)r[j]=-1;}
  return r;
 });
}
function smith(t,k=10){
 const m=3**k,mod=x=>((x%m)+m)%m; const A=weights(t).map(r=>Int32Array.from(r,mod)),N=A.length,h=[];
 const p=[1];for(let i=1;i<=k;i++)p.push(p.at(-1)*3);
 const val=n=>{if(!n)return k;let j=0;while(n%3===0){j++;n/=3;}return j;};
 function inv(a){let r=m,b=0,c=1;while(a){const q=Math.floor(r/a);[r,a]=[a,r%a];[b,c]=[c,b-q*c];}return mod(b);}
 for(let n=0;n<N;n++){
  let v=k, I,J;
  select:for(let i=n;i<N;i++)for(let j=n;j<N;j++){const w=val(A[i][j]);if(w<v){v=w;I=i;J=j;if(!v)break select;}}
  if(v===k){h.push(...Array(N-n).fill(k));break;}
  [A[I],A[n]]=[A[n],A[I]];if(J!==n)for(const a of A)[a[J],a[n]]=[a[n],a[J]];
  const pp=p[v],a=A[n],c=inv(a[n]/pp);
  for(let j=n;j<N;j++)a[j]=mod(c*a[j]);
  for(let i=n+1;i<N;i++){const w=A[i][n]/pp;if(w)for(let j=n;j<N;j++)A[i][j]=mod(A[i][j]-w*a[j]);}
  h.push(v);
 }
 const ans={};for(const j of h)if(j)ans[j]=(ans[j]||0)+1;return ans;
}

const V27=new Map();
for(let t=0;t<27;t++){
 const x=smith(t,3), key=[x[1]||0,x[2]||0,x[3]||0].join(",");
 const y=V27.get(key)??[];y.push(t);V27.set(key,y);
}
const results=Object.fromEntries(V27);
const expected={"24,24,11":[0],"8,1,7":[1,2,4,5,7,8,10,11,13,14,16,17,19,20,22,23,25,26],
 "35,8,16":[3,12],"43,6,10":[6,15,24],"24,27,8":[9],"24,19,16":[18],"35,0,24":[21]};
if(JSON.stringify(results)!==JSON.stringify(expected))throw Error("truncated 3-Smith census");
console.log(results);
```
