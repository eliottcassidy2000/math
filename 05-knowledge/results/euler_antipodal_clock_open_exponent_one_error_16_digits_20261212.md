# Opening the Galois exponent palette cuts fixed one-error correction to 16 digits

The [fixed exponent-3/5 optimum of 22](https://github.com/eliottcassidy2000/math/commit/e9e069829d54dfe1895e48ccd54616562a6ed92d) is exact for those two registers. It does not persist if the observer can choose the odd exponent of each indexed read. At dyadic half-length 16, the following bank uses 16 distinct nonconstant digits and corrects one arbitrary wrong reply. List positions by exponent and zero-based uniformizer digit index.
```
 1 : 8
 3 : 11,12,17,18,20
 5 : 7,13,14,16
 7 : 23
 9 : 16
11 : 18,20
13 : 16
19 : 20
```
All 2,048 projected words are distinct; their minimum distance is exactly 3 over the 2,096,128 unordered pairs. There are 20,480 pairs at distance 3. All columns are balanced. The affine span has dimension 13 and the translation kernel has order 64, so this particular code is not a linear Hamming code in the reported coordinates. The universal radius-one packing bound gives at least 15 digits, since 2048(1+m)<=2^m; hence the open-palette optimum is **15 or 16**, not asserted exact. This indexed model is different from the [adaptive streaming-prefix frontier](https://github.com/eliottcassidy2000/math/commit/b300dbf27354e5d206e52ac74ef5aefaecefbae0).

## Construction route

Start from the 22-digit distance-3 fixed bank. Remove two old coordinates and look for a single new exponent/index that separates every pair now at distance two; reject the removal if any pair fell to distance one. This only needs to consider pairs initially at distance at most four. Iterate this move to reach 18. Then remove three and add two: pairs at distance one must be separated by both additions, pairs at distance two by at least one, and pairs at distance zero rule out that removal. Two such rounds give the displayed bank, with final distance checked independently against every class pair. The useful extra views include exponents from the individually nondecoding residue classes.

## Literal replay

```js
const words=(d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};
const V=Array.from({length:16},(_,i)=>words(16,2*i+1));
const I=[8,43,44,49,50,52,71,77,78,80,119,144,178,180,208,308];
const A=Array.from({length:2048},(_,u)=>I.reduce((x,j,k)=>x|(+V[j>>5][u][j%32]<<k),0));
const H=Array(17).fill(0);
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
 let w=A[i]^A[j],k=0;
 while(w){k++;w&=w-1;}H[k]++;
}
if(H[0]+H[1]+H[2] || H[3]!==20480)throw Error("distance");
const S=new Set(A);
const K=A.map(x=>x^A[0]).filter(k=>A.every(x=>S.has(x^k)));
if(K.length!==64)throw Error("translation kernel");
console.log({classes:A.length,minimum:3,H,translationKernel:K.length});
```
