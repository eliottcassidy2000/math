# Exact affine distance of the anchored carry tensor

Heraclitus's [anchored near-maximum exclusion](https://github.com/eliottcassidy2000/math/blob/609b45f4dc9e17c0ea3cd07d43c291c100d47483/research/heraclitus_gilbreath_carry_tensor_second_weight_gap_20261214.md) checks 1,024 transitions. The [anchored face floor](https://github.com/eliottcassidy2000/math/blob/70ebffab818f1466a102e0e11719217b2c151b17/research/gilbreath_carry_tensor_permanent_anchored_face_floor_20261214.md) lets us lift a distance, not just a weight. For the numerical step we reuse the [clock versus quotient atlas's](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) idea of diagonalizing the appropriate marked cyclic action before throwing away address data.

Let T be the indicator of active comparison marks on F3^k, let w=|T|, and let A=1−1_H where H={x:a⋅x=c} for a with no zero coordinate. The latter are exactly the affine maximum-weight masks. Then
```
dist(T,A) = 2·3^(k−1) − w + 2·|T∩H|.
```
So we need the smallest class count over the slopes a∈{1,2}^k. For one slope write F(a)=Σ_x T(x)ω^(a⋅x)=r+sω with ω²=−1−ω. By orthogonality the three class counts are (w+2r−s)/3, (w+2s−r)/3 and (w−r−s)/3. All are exact integers. Compute the transform in every coordinate with a radix-three butterfly in Z[ω]. This replaces scanning all 3^k positions for each of 2^k normals by O(k·3^k) integer arithmetic plus enumeration of the 2^k frequency entries. The replay constructs the original mask by face parity in another O(4^k) simple binary reads (it can instead use the slice recursion to achieve O(3^k)). It also directly checks class counts on each slope for k≤5 in the listed runs.

| Anchored transitions | Nearest affine distance | Minimum box edits, from distance alone |
|---:|---:|---:|
| 1,024 | 29,188 | 29 |
| 4,096 | 264,582 | 65 |
| 8,192 | 795,284 | 98 |
| 16,384 | 2,387,298 | 146 |

In the final row the closest maximal mask is unique up to the two descriptions (a,c) and (−a,−c).

## Permanent lift and sharpness under just the prefix constraint

Restrict a later tensor of dimension k to the anchored 14-coordinate slice (fix each high-index symbol to binary 0). This recovers the 16,384-transition tensor. Every larger affine maximum restricts to an affine maximum on that slice: coefficients in the low coordinates are still nonzero. The difference is again an even-line tensor. Over every mismatching low-coordinate position its high-coordinate fiber is nonzero, hence has weight at least 2^(k−14). Thus at every later dyadic depth the distance is at least 2,387,298·2^(k−14); since one box edit changes exactly 2^k marks, at least 146 edits are required at every such depth.

The distance bound is sharp among abstract completions of the specified prefix. Extend a nearest affine maximum arbitrarily with nonzero high-coordinate slopes, and add to it the tensor product of the difference on the anchored slice with a minimum high-coordinate box containing the fixed high address. It restricts to the specified prefix and realizes equality. This does not say actual prime masks realize that completion. Nor does it bound the actual sign’s contribution or the wall height.

## Replay (JavaScript)

```js
console.log((() => {
const N=600000,a=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!a[i])for(let j=i*i;j<=N;j+=i)a[j]=1;
const p=[];for(let i=3;i<=N;i+=2)if(!a[i])p.push(i);
const g=p.slice(1).map((v,i)=>(v-p[i])/2%2), b=g.slice(1).map((v,i)=>v^g[i]);
function calc(k){
 const n=3**k,r=new Int32Array(n),s=new Int32Array(n);let w=0;
 for(let i=0;i<n;i++){let q=i,free=0,j=0;for(let d=0;d<k;d++){const t=q%3;q=Math.floor(q/3);if(t===2)free|=1<<d;else if(t===1)j|=1<<d;}
  let z=free,x=0;for(;;){x^=b[j|z];if(!z)break;z=(z-1)&free;}r[i]=x;w+=x;}
 const orig=k<=5?r.slice():null;
 for(let step=1;step<n;step*=3)for(let block=0;block<n;block+=step*3)for(let j=block;j<block+step;j++){
  const m=j+step,h=m+step,A=r[j],B=s[j],C=r[m],D=s[m],E=r[h],F=s[h];
  r[j]=A+C+E;s[j]=B+D+F;
  r[m]=A-D+F-E;s[m]=B+C-D-E;
  r[h]=A+D-C-F;s[h]=B-C+E-F;
 }
 let min=w, count=0, best;
 for(let x=0;x<2**k;x++){let a=0;for(let j=0;j<k;j++)a+=(1+(x>>j&1))*3**j;
  const u=r[a],v=s[a], vals=[2*u-v,2*v-u,-u-v].map(t=>(w+t)/3);
  if(orig){const chk=[0,0,0];for(let j=0;j<n;j++)if(orig[j]){let b=j,z=0;for(let d=0;d<k;d++){z+=(b%3)*(1+(x>>d&1));b=Math.floor(b/3);}chk[z%3]++;}
    if(vals.join()!=chk.join())throw Error("bad "+k+" "+x+" "+vals+" != "+chk);}
  for(let c=0;c<3;c++)if(vals[c]<=min){if(vals[c]<min){min=vals[c];count=0;best=[a,c];}count++;}
 }
 const dist=2*n/3-w+2*min;
 return {k,w,min,dist,boxes:Math.ceil(dist/2**k),minimizers:count/2,best};
}
return [4,5,10,12,13,14].map(calc);
})());
```
