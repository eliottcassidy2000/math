# Exact color-support enumerator for every terminal read budget

[Weil's prime-color boundary spectrum](https://github.com/eliottcassidy2000/math/blob/21d769c7f3a39255d2b25d7d4ba7a599cc4bda38/research/weil-gilbreath-fringe-prime-color-boundary-spectrum.md) counts all characters for a full dyadic terminal bank. At aligned length n=mK, with K a power of two, there is also a two-state recursion for **any smaller terminal budget k≤K**. It counts the exact supports on prime residue colors, and hence the full i.i.d. comparison chi-square, without enumerating the 2^k characters. No independence assumption is needed for the support count.

## Peel off the endpoint character

For H dyadic, let C(H,j) be the span over F₂ of the coefficient strings of (1+X)^i for H−j≤i<H, with C(H,0)={0}. Let E_b(H,j;y) enumerate strings v in this span with first bit b, giving weight y for each one *other than that first bit*. Then the exact prime-color support polynomial for the last k reads, including the zero character, is
```
(1+z^(2R)) E_0(K,k−1;z^L) + 2 z^L E_1(K,k−1;z^L),
L = 2^popcount(m−1),   R = L/2^v₂(m).
```
Indeed, multiplication by 1+X takes a low-address pool mask W in C(K,k) to V+c(1+X^K), where V ranges over C(K,k−1) and c∈{0,1} is independent. In the derivative string, the internal boundary count is the weight w of V away from its first bit, and the endpoint bits are (b XOR c,c). Each internal transition contributes L prime-color reads. If b=0, the two choices of c give either no endpoint contribution or 2R, because consecutive high blocks glue. If b=1, exactly one endpoint contributes L, for either c. Thus the result counts the actual named-character supports; repeated weights retain their multiplicities.

## Two-state recursion

At j=0 the pair (E_0,E_1) is (1,0); at H=j=1 it is (1,1). Write H=2h. If j≤h, the strings are (u,u), so
```
E_b(2h,j;y) = y^b E_b(h,j;y²).
```
Otherwise they are (u XOR v,u), with u free and v in C(h,j−h). Put q=2y/(1+y²). At every coordinate except zero the two values of u contribute factor (1+y²) when v is zero and 2y when v is one. At zero the first bit fixes u, giving only the corresponding second-half bit. Therefore
```
E_b(2h,j;y) = (1+y²)^(h−1) [
 y^b E_0(h,j−h;q) + y^(1−b) E_1(h,j−h;q)].
```
These are polynomial identities even where the displayed rational substitution is undefined: expand the product before specializing. Jointly computing the two states gives one recursion per dyadic scale. For independent prime-color signs of mean λ, substitute z=λ² and subtract 1 to get the exact chi-square divergence from uniform. The polynomial by itself is just a combinatorial statement on which correlations would need to be controlled for actual primes.

### Integer coefficient replay

```js
const bin=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
function E(H,j){
 const o=()=>Array(H).fill(0),a=[o(),o()];
 if(!j){a[0][0]=1;return a;} if(H===1){a[0][0]=a[1][0]=1;return a;}
 const h=H/2;
 if(j<=h){
  const t=E(h,j);
  for(let b=0;b<2;b++)for(let w=0;w<h;w++)a[b][2*w+b]+=t[b][w];
 }else{
  const t=E(h,j-h);
  for(let b=0;b<2;b++)for(let c=0;c<2;c++)for(let w=0;w<h;w++)
   for(let r=0;r<h-w;r++)a[b][w+2*r+(b^c)]+=t[c][w]*2**w*bin(h-1-w,r);
 }
 return a;
}
const pc=m=>m.toString(2).replace(/0/g,"").length, add=(M,i,v)=>M[i]=(M[i]??0)+v;
for(let K=1;K<=16;K*=2)for(let k=1;k<=Math.min(K,8);k++)for(let m=1;m<=12;m++){
 const L=2**pc(m-1);let r=m,R=L;while(r%2===0){r/=2;R/=2;}
 const got={},want={},[E0,E1]=E(K,k-1);
 for(let i=0;i<K;i++){
  if(E0[i]){add(got,L*i,E0[i]);add(got,L*i+2*R,E0[i]);}
  if(E1[i])add(got,L*(i+1),2*E1[i]);
 }
 for(let mask=0;mask<1<<k;mask++){
  let W=0;for(let i=0;i<k;i++)if(mask>>i&1){
   const j=K-k+i;for(let b=0;b<K;b++)if((b&j)===b)W^=1<<b;
  }
  let last=0,count=0;for(let i=0;i<m*K;i++){
   const hi=Math.floor(i/K),x=((hi&(m-1))===hi)?((W>>(i%K))&1):0;
   count+=x!==last;last=x;
  }
  add(want,count+last,1);
 }
 if(JSON.stringify(got)!==JSON.stringify(want))throw Error([K,k,m]);
}
```
