# All-prime common-matching loss: sharp factor 2500 for centered quartets

This gives an unbounded symmetric-quartic counterpart to the [sharp cubic factor 8](https://github.com/eliottcassidy2000/math/blob/3bb5dcf9951299016681a7e88a82cedf2ccd5f1c/research/ramanujan-gilbreath-ideal-moment-common-matching-factorial-loss-sharp-cubic-eight.md). The loss is the product of row LCMs of all absolute differences, divided by the largest product over one matching. For distinct reflection-symmetric integer quartets with their first three power sums equal, it is at least **2500**. Equality, up to rational scaling, common translation and swapping the lists, is uniquely the centered radii **(9,7) versus (11,3)**. Integer sites (1,2,9,10) and (0,4,7,11) attain it. Nonsymmetric quartets are not classified here.

## The best matching is forced

The two centers coincide by the first moment. Write their radii as r>s>0 and R>S>0, swapping lists so R>r. The second moment gives r²+s²=R²+S², hence R>r>s>S. The third moment is then automatic. Erase the signs on the two copies of each radius. Every absolute difference is at most the corresponding sum of radii, with strict inequality on same-sign pairs. After erasing signs the two-by-two matching-count matrix has row and column sums 2. Its maximum sum-product pairs the larger radius of each list with the smaller of the other, because (r+S)(s+R)>(r+R)(s+S). That bound is attained by opposite-sign pairs, uniquely. Thus the loss is (αβ)² where α is the row LCM at r divided by r+S and β is the row LCM at s divided by s+R.

For the span-65 actual-prime pair, the free sites are (15,18,29,32) and (14,20,27,33), with center 47/2 and doubled radii (17,11) and (19,7). The formula gives αβ=180, hence loss 32,400, agreeing with [the independent CRT split calculation](https://github.com/eliottcassidy2000/math/blob/de0c5faaa542dc46fa7747fad0edebdc544c7b70/research/gilbreath-ideal-moment-alias-prime-power-splitting-tree.md#the-later-actual-width-seven-pair). Matching loss is not a prediction of the apex.

## Finite certificate with no height restriction

Normalize r+S=1. Let w=r+R and V=s+R. As r+R is a larger distance in row r, w=α/q for some integer 1≤q<α. Thus α≥2. Two distances in row s are Z=s+S and Y=R−s. Both fall below V, and (Z+Y)/V=(R+S)/(s+R)>1/2. At least one of Z/V and Y/V therefore equals β/j for an integer β<j<4β. Checking αβ≤50 is now a fixed small enumeration without a root-height bound.

If t=Z/V, then V=(w−1)/(1−t). Write x=S, r=1−x, R=w−1+x and s=V−R. The square-sum condition gives x=((V−w+1)²−w(w−2))/(2(V+1)). If t=Y/V, the square-sum condition instead gives tV²+(1+t)V+1−2w=0 and x=(1+t)V/2−w+1. There is at most one positive root, and rational radii require a rational root. Clear denominators, test the integer discriminant for a square, then validate the resulting primitive radii and both row LCMs. Of 19,054 branches only the primitive tuple above survives.

```js

function symmetricCensus(){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error();if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g];};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const abs=a=>a>=0n?a:-a,one=F(1),two=F(2);const square=a=>mul(a,a);
const out=new Map();let tried=0;
for(let a=2;a<=50;a++)for(let b=1;a*b<=50;b++)for(let q=1;q<a;q++)for(let j=b+1;j<4*b;j++)for(let mode=0;mode<2;mode++){
 tried++;const w=F(a,q), t=F(b,j);let V,x;
 if(mode===0){
  V=div(sub(w,one),sub(one,t));const h=add(sub(V,w),one);
  x=div(sub(square(h),mul(w,sub(w,two))),mul(two,add(h,w)));
 }else{
  let A=BigInt(b*q),B=BigInt((j+b)*q),C=BigInt((q-2*a)*j),D=B*B-4n*A*C, K=BigInt(Math.floor(Math.sqrt(Number(D))));
  if(K*K!==D)continue;
  V=F(K-B,2n*A);x=add(sub(div(mul(add(one,t),V),two),w),one);
 }
 let S=x,R=add(sub(w,one),x),r=sub(one,x),s=sub(V,R);
 let Q=[r,s,R,S].reduce((l,f)=>lcm(l,f[1]),1n);
 let [ri,si,Ri,Si]=[r,s,R,S].map(f=>f[0]*(Q/f[1]));
 if(!(Ri>ri&&ri>si&&si>Si&&Si>0n))continue;
 if(ri*ri+si*si!==Ri*Ri+Si*Si)continue;
 const row=u=>[abs(u-Ri),u+Ri,abs(u-Si),u+Si].reduce(lcm,1n);
 if(row(ri)!==BigInt(a)*(ri+Si)||row(si)!==BigInt(b)*(si+Ri))continue;
 let g=[ri,si,Ri,Si].reduce(gcd),key=[ri/g,si/g,Ri/g,Si/g].join(",");
 out.set(key,[a,b]);
}
return {tried,solutions:[...out]};
}
const got=symmetricCensus();
if(JSON.stringify(got)!=='{"tried":19054,"solutions":[["9,7,11,3",[5,10]]]}')throw Error(JSON.stringify(got));
console.log(got);
```
