# The spectral twins stop being coefficientwise ordered at 18 vertices

The [two even carousel maximizers](lagrange_spectral_carousel_twins_distinguished_by_hamilton_quartic_20261212.md) give the same spectral profile and different actual Hamilton profiles. Let \(F_+\) be the normalized Hamilton response of the doubled odd carousel and \(F_-\) that of the antipodal-zero carousel. The doubled board wins coefficientwise at orders 6, 10 and 14. That pattern breaks at the next eligible order, **18**, although the advantage is still strict at every physical bias \(0<|t|\le1\).

The exact coefficients of \(18!(F_+-F_-)\), in increasing even degrees \(4,6,\ldots,16\), are:

```
50214695731200
41937548083200
15074441625600
2954876682240
270525726720
-7134511104
23466147840
```

In particular the \(t^{14}\) coefficient is \(-7,134,511,104\). This is the first failure among the eligible orders. It cannot cause a sign reversal on the physical interval: its magnitude is less than the positive \(t^{12}\) coefficient, and \(t^{14}\le t^{12}\) there. Thus an all-order proof, if true, needs a weaker invariant than coefficientwise positivity or a correction mixing different orders.

## Endpoint parity is the extra variable

For any prescribed group word in which each group occurs twice, expand the product of edge weights over chosen steps. If endpoints of the resulting selected runs are called odd positions, the antipodal switch multiplies that term by the product of the sheet signs at just those positions: the interior signs cancel. Averaging over the two assignments of the sheets in each group kills the term if any group has exactly one odd position. If every group has zero or two, it multiplies by \((-1)^{\#\text{runs}}\). The doubled board has no such multiplier. This identity is exact before summing over group words. It explains why the marked open response doesn't factor through closed spectra, and identifies a signed cancellation rule to use instead of an order on every individual coefficient.

## Exact replay

The recurrence appends a last vertex, multiplying its path polynomial by \(1+t a_{ij}\). Float64 additions below are **integer exact** through subset size 16: even summing absolute contributions, a fixed endpoint and degree on \(k\) vertices has bound \((k-1)!\binom{k-1}{d}\), below \(2^{53}\) for all \(k\le16\). The last two layers are summed in BigInt. No roundoff is used to decide a coefficient.

```js
function coeff(n,minus){
const m=n/2,full=(1<<n)-1;
const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
 const d=((j>>1)-(i>>1)+m)%m;return d?(d<=m/2?1:-1)*(minus&&(i+j)%2?-1:1):0;
}));
const sizes=Array.from({length:n+1},()=>[]), pop=new Uint8Array(full+1), ix=new Int32Array(full+1);
for(let s=1;s<=full;s++){pop[s]=pop[s>>1]+(s&1);ix[s]=sizes[pop[s]].length;sizes[pop[s]].push(s);}
let dp=new Float64Array(n*n);
for(let j=0;j<n;j++)dp[j*n+j]=1;
for(let k=1;k<16;k++){
 const z=new Float64Array(sizes[k+1].length*n*(k+1));
 for(const s of sizes[k]){
  const m0=ix[s]*n*k;
  for(let a=full^s;a;a&=a-1){
   const J=a&-a,j=31-Math.clz32(J), to=(ix[s|J]*n+j)*(k+1);
   for(let b=s;b;b&=b-1){
    const i=31-Math.clz32(b&-b), ai=A[i][j],from=m0+i*k;
    for(let d=0;d<k;d++){const c=dp[from+d];z[to+d]+=c;z[to+d+1]+=ai*c;}
   }
  }
 }
 dp=z;
}
function go(s,j){
 const k=pop[s],t=s^(1<<j);
 if(k===16){const a=(ix[s]*n+j)*16;return Array.from({length:16},(_,d)=>BigInt(dp[a+d]));}
 const z=Array(k).fill(0n);
 for(let b=t;b;b&=b-1){const i=31-Math.clz32(b&-b), ai=BigInt(A[i][j]),x=go(t,i);
  for(let d=0;d<k-1;d++){z[d]+=x[d];z[d+1]+=ai*x[d];}
 }
 return z;
}
const z=Array(n).fill(0n);
for(let j=0;j<n;j++){const x=go(full,j);for(let d=0;d<n;d++)z[d]+=x[d];}
return z;
}
const a=coeff(18,false), b=coeff(18,true);
console.log(a.map((x,i)=>(x-b[i]).toString()));
```
